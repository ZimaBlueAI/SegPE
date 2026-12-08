"""NPU barcode distance worker for SegPE.

Supported backends (SEGPE_NPU_BACKEND=auto|ascend-torch|qnn|onnx-dml|cuda|cpu):
  - ascend-torch : PyTorch NPU backend (2-stream double buffer + on-device reduction)
  - qnn          : ONNX Runtime QNN execution provider (quantized UINT8 graph)
  - onnx-dml     : ONNX Runtime DirectML execution provider
  - cuda         : PyTorch CUDA backend
  - cpu          : Portable CPU fallback

Architecture highlights:
  1. Zero-copy shared-memory (mmap) IPC with Rust (12-byte control header).
  2. Compact 256x16 byte-to-onehot LUT unpacking.
  3. 16-aligned matrix padding + tiled streaming.
  4. On-device max/argmax reduction + O(1) host close-neighbor tie resolution.
  5. 2-stream asynchronous double buffering overlapping H2D, Compute, and D2H.
"""
import mmap
import os
import struct
import sys

if __name__ == "__main__":
    protocol = os.fdopen(os.dup(sys.stdout.fileno()), "wb")
    os.dup2(sys.stderr.fileno(), sys.stdout.fileno())

import numpy as np


def pad16(v: int) -> int:
    return (v + 15) & ~15


def build_byte_lut(dtype=np.float16) -> np.ndarray:
    """256x16 lookup table mapping one 2-bit packed byte (4 bases) -> 16 one-hot channels."""
    lut = np.zeros((256, 16), dtype=dtype)
    for bv in range(256):
        for b in range(4):
            base = (bv >> (2 * b)) & 3
            lut[bv, 4 * b + base] = 1
    return lut


def unpack_keys_onehot_np(keys: np.ndarray, width: int, k_pad: int, lut: np.ndarray) -> np.ndarray:
    """Fast vectorized 2-bit u64 -> [N, k_pad] one-hot matrix using the 256x16 LUT."""
    n = keys.shape[0]
    n_bytes = (width + 3) // 4
    raw_bytes = keys.view(np.uint8).reshape(n, 8)[:, :n_bytes]
    full = lut[raw_bytes].reshape(n, n_bytes * 16)
    k_used = width * 4
    out = np.zeros((n, k_pad), dtype=lut.dtype)
    out[:, :k_used] = full[:, :k_used]
    return out


# =============================================================================
# Minimal Pure-Python ONNX Graph Builder (zero external `onnx` dependency!)
# Emits valid ONNX IR v8 / opset 13 protobuf for:
#   Q [N, K_pad] (fp16/fp32) @ R_T [K_pad, M_pad] -> scores -> TopK(k=2, axis=1)
# =============================================================================
def _pb_varint(v: int) -> bytes:
    if v < 0:
        v &= (1 << 64) - 1
    out = bytearray()
    while True:
        b = v & 0x7F
        v >>= 7
        if v:
            out.append(b | 0x80)
        else:
            out.append(b)
            break
    return bytes(out)


def _pb_tag(field: int, wire: int) -> bytes:
    return _pb_varint((field << 3) | wire)


def _pb_bytes(field: int, data: bytes) -> bytes:
    return _pb_tag(field, 2) + _pb_varint(len(data)) + data


def _pb_str(field: int, s: str) -> bytes:
    return _pb_bytes(field, s.encode("utf-8"))


def _pb_int(field: int, v: int) -> bytes:
    return _pb_tag(field, 0) + _pb_varint(v)


def _pb_tensor(name: str, arr: np.ndarray, elem_type: int) -> bytes:
    parts = [b"".join(_pb_int(1, d) for d in arr.shape)]
    parts.append(_pb_int(2, elem_type))
    parts.append(_pb_str(8, name))
    parts.append(_pb_bytes(9, arr.tobytes()))
    return b"".join(parts)


def _pb_value_info(name: str, elem_type: int, shape: list) -> bytes:
    dims = b"".join(_pb_bytes(1, _pb_int(1, d)) for d in shape)
    tshape = _pb_bytes(2, dims)
    ttype = _pb_int(1, elem_type) + tshape
    tp = _pb_bytes(1, ttype)
    return _pb_str(1, name) + _pb_bytes(2, tp)


def _pb_attr_int(name: str, v: int) -> bytes:
    return _pb_str(1, name) + _pb_int(3, v) + _pb_int(20, 2)


def _pb_attr_ints(name: str, vals: list) -> bytes:
    return _pb_str(1, name) + b"".join(_pb_int(8, v) for v in vals) + _pb_int(20, 7)


def _pb_node(op_type: str, inputs: list, outputs: list, attrs: list = ()) -> bytes:
    out = []
    for i in inputs:
        out.append(_pb_str(1, i))
    for o in outputs:
        out.append(_pb_str(2, o))
    out.append(_pb_str(4, op_type))
    for a in attrs:
        out.append(_pb_bytes(5, a))
    return b"".join(out)


def build_matmul_argmax_onnx(refs_t: np.ndarray, batch_n: int, mode: str = "qdq_u8") -> bytes:
    """Build a 100% HTP-native single-fused static ONNX graph (NO TopK, NO Equal/Cast/ReduceSum):
      S = MatMul(Q, R_T)
      S1 = ReduceMax(S, axis=1, keepdims=0)
      I1 = ArgMax(S, axis=1, keepdims=0)

    When `mode == "qdq_u8"`, wraps MatMul + ReduceMax in zero-error QDQ UINT8
    (scale=1.0, zp=0; inputs in {0,1}, scores in [0,32]) and runs ArgMax directly
    on UINT8 S_U8 so the entire graph stays inside on-chip NPU SRAM
    with ZERO HTP->CPU fallback copies.
    """
    k_pad, m_pad = refs_t.shape
    nodes = []
    inits = []

    if mode == "qdq_u8":
        inp_elem = 2  # UINT8
        r_u8 = np.ascontiguousarray(refs_t.astype(np.uint8))
        inits.append(_pb_tensor("R_U8", r_u8, 2))
        inits.append(_pb_tensor("ONE_F32", np.array(1.0, dtype=np.float32), 1))
        inits.append(_pb_tensor("ZERO_U8", np.array(0, dtype=np.uint8), 2))
        nodes.append(_pb_node("DequantizeLinear", ["Q", "ONE_F32", "ZERO_U8"], ["Q_F"]))
        nodes.append(_pb_node("DequantizeLinear", ["R_U8", "ONE_F32", "ZERO_U8"], ["R_F"]))
        nodes.append(_pb_node("MatMul", ["Q_F", "R_F"], ["S_F"]))
        nodes.append(_pb_node("QuantizeLinear", ["S_F", "ONE_F32", "ZERO_U8"], ["S_U8"]))
        nodes.append(_pb_node("DequantizeLinear", ["S_U8", "ONE_F32", "ZERO_U8"], ["S_D"]))
        nodes.append(_pb_node("ReduceMax", ["S_D"], ["S1_F"], [_pb_attr_ints("axes", [1]), _pb_attr_int("keepdims", 0)]))
        nodes.append(_pb_node("QuantizeLinear", ["S1_F", "ONE_F32", "ZERO_U8"], ["S1"]))
        nodes.append(_pb_node("ArgMax", ["S_U8"], ["I1"], [_pb_attr_int("axis", 1), _pb_attr_int("keepdims", 0)]))
        out_s1_elem = 2  # UINT8 (1 byte/read D2H!)
    else:
        use_fp16 = mode == "fp16"
        inp_elem = 10 if use_fp16 else 1
        out_s1_elem = inp_elem
        dtype = np.float16 if use_fp16 else np.float32
        r_arr = np.ascontiguousarray(refs_t.astype(dtype))
        inits.append(_pb_tensor("R_T", r_arr, inp_elem))
        nodes.append(_pb_node("MatMul", ["Q", "R_T"], ["S"]))
        nodes.append(_pb_node("ReduceMax", ["S"], ["S1"], [_pb_attr_ints("axes", [1]), _pb_attr_int("keepdims", 0)]))
        nodes.append(_pb_node("ArgMax", ["S"], ["I1"], [_pb_attr_int("axis", 1), _pb_attr_int("keepdims", 0)]))

    inp_q = _pb_value_info("Q", inp_elem, [batch_n, k_pad])
    out_s1 = _pb_value_info("S1", out_s1_elem, [batch_n])
    out_i1 = _pb_value_info("I1", 7, [batch_n])  # INT64

    graph = (
        b"".join(_pb_bytes(1, n) for n in nodes)
        + _pb_str(2, "segpe_barcode_fused_htp")
        + b"".join(_pb_bytes(5, t) for t in inits)
        + _pb_bytes(11, inp_q)
        + _pb_bytes(12, out_s1)
        + _pb_bytes(12, out_i1)
    )
    opset = _pb_str(1, "") + _pb_int(2, 13)
    return _pb_int(1, 8) + _pb_bytes(7, graph) + _pb_bytes(8, opset)


# =============================================================================
# Backend 1: PyTorch NPU / CUDA / CPU
# =============================================================================
class TorchBackend:
    def __init__(self, device_str: str, codes: np.ndarray, labels: np.ndarray, width: int, precision: str):
        import torch

        self.torch = torch
        self.device = torch.device(device_str)
        self.is_npu = device_str.startswith("npu")
        self.is_cuda = device_str.startswith("cuda")
        self.width = width
        self.count = len(codes)
        self.k_used = width * 4
        self.k_pad = pad16(self.k_used)
        self.m_pad = pad16(max(self.count, 2))
        self.n_bytes = (width + 3) // 4
        self.labels_np = labels.astype(np.uint32)
        self.unique_labels = len(np.unique(labels)) == len(labels)

        # Resident on-device 256x16 byte->onehot LUT (8x smaller H2D!)
        self.dtype = torch.float16 if (self.is_npu or self.is_cuda) else torch.float32
        lut_np = build_byte_lut(np.float16 if self.dtype == torch.float16 else np.float32)
        self.lut = torch.from_numpy(lut_np).to(self.device)

        # Resident on-device transposed reference matrix R_T[k_pad, m_pad]
        refs_row = unpack_keys_onehot_np(codes, width, self.k_pad, lut_np)
        refs_t = np.zeros((self.k_pad, self.m_pad), dtype=lut_np.dtype)
        refs_t[:, : self.count] = refs_row.T
        self.refs_t = torch.from_numpy(refs_t).to(self.device).contiguous()
        self.labels_dev = torch.from_numpy(
            np.pad(labels.astype(np.int32), (0, self.m_pad - self.count), constant_values=65536)
        ).to(self.device)

        # Optional INT8 matrix path when supported by the NPU runtime
        self.use_int8 = False
        if precision == "int8" and self.is_npu:
            try:
                import torch_npu  # noqa: F401
                if hasattr(torch_npu, "npu_quant_matmul"):
                    self.refs_i8 = self.refs_t.to(torch.int8).contiguous()
                    self.lut_i8 = self.lut.to(torch.int8).contiguous()
                    self.scale_ones = torch.ones((self.m_pad,), dtype=torch.float32, device=self.device)
                    # Quick smoke test on tiny dummy input
                    dummy = torch.zeros((16, self.k_pad), dtype=torch.int8, device=self.device)
                    _ = torch_npu.npu_quant_matmul(dummy, self.refs_i8, self.scale_ones, output_dtype=torch.float16)
                    self.use_int8 = True
            except Exception:
                self.use_int8 = False

        # 2-stream async double buffering
        self.streams = None
        if self.is_npu:
            import torch_npu
            self.streams = [torch_npu.npu.Stream(), torch_npu.npu.Stream()]
        elif self.is_cuda:
            self.streams = [torch.cuda.Stream(), torch.cuda.Stream()]

        self.chunk = 32768

    def _compute_chunk(self, raw_bytes_np: np.ndarray, radius: int, unknown: int):
        torch = self.torch
        n = raw_bytes_np.shape[0]
        n_pad = pad16(n)
        if n_pad > n:
            padded = np.zeros((n_pad, self.n_bytes), dtype=np.uint8)
            padded[:n] = raw_bytes_np
            raw_bytes_np = padded
        b_dev = torch.from_numpy(raw_bytes_np).to(self.device, non_blocking=True).long()
        if self.use_int8:
            import torch_npu
            q_full = self.lut_i8[b_dev].reshape(n_pad, self.n_bytes * 16)
            if self.k_pad > self.n_bytes * 16:
                q = torch.zeros((n_pad, self.k_pad), dtype=torch.int8, device=self.device)
                q[:, : self.k_used] = q_full[:, : self.k_used]
            else:
                q = q_full[:, : self.k_pad].contiguous()
            scores = torch_npu.npu_quant_matmul(q, self.refs_i8, self.scale_ones, output_dtype=torch.float16)
        else:
            q_full = self.lut[b_dev].reshape(n_pad, self.n_bytes * 16)
            if self.k_pad > self.n_bytes * 16:
                q = torch.zeros((n_pad, self.k_pad), dtype=self.dtype, device=self.device)
                q[:, : self.k_used] = q_full[:, : self.k_used]
            else:
                q = q_full[:, : self.k_pad].contiguous()
            scores = torch.matmul(q, self.refs_t)

        # Mask padded columns beyond self.count so they can never win Top-2
        if self.m_pad > self.count:
            scores[:, self.count :] = -1.0

        # On-device Top-2 + label tie-break (only 4 bytes/read D2H!)
        if self.unique_labels or self.count <= 2:
            vals, idxs = torch.topk(scores[:n], k=2, dim=1, largest=True, sorted=True)
            s1 = vals[:, 0]
            s2 = vals[:, 1]
            l1 = self.labels_dev[idxs[:, 0]]
            l2 = self.labels_dev[idxs[:, 1]]
            ok = (self.width - s1) <= radius
            tie = (s1 == s2) & (l1 != l2)
            win_l = torch.where(tie, torch.minimum(l1, l2), l1)
            packed = torch.where(ok, win_l | (tie.to(torch.int32) << 16), torch.tensor(unknown, dtype=torch.int32, device=self.device))
        else:
            s_slice = scores[:n, : self.count]
            best = s_slice.max(dim=1, keepdim=True).values
            winners = s_slice == best
            lbl_row = self.labels_dev[: self.count].unsqueeze(0)
            low = torch.where(winners, lbl_row, torch.tensor(65536, dtype=torch.int32, device=self.device)).min(dim=1).values
            high = torch.where(winners, lbl_row, torch.tensor(0, dtype=torch.int32, device=self.device)).max(dim=1).values
            ok = (self.width - best[:, 0]) <= radius
            tie = low != high
            packed = torch.where(ok, low | (tie.to(torch.int32) << 16), torch.tensor(unknown, dtype=torch.int32, device=self.device))
        return packed.to("cpu", non_blocking=True)

    def resolve(self, keys: np.ndarray, radius: int, unknown: int, out_buf: np.ndarray):
        n = keys.shape[0]
        if n == 0:
            return
        raw_all = np.ascontiguousarray(keys.view(np.uint8).reshape(n, 8)[:, : self.n_bytes])
        with self.torch.no_grad():
            if self.streams is None or n <= self.chunk:
                for start in range(0, n, self.chunk):
                    end = min(n, start + self.chunk)
                    res = self._compute_chunk(raw_all[start:end], radius, unknown)
                    out_buf[start:end] = res.numpy().view(np.uint32)
                return

            # 2-stream double-buffered pipeline
            pending = [None, None]
            slot = 0
            for start in range(0, n, self.chunk):
                if pending[slot] is not None:
                    self.streams[slot].synchronize()
                    ps, pe, pt = pending[slot]
                    out_buf[ps:pe] = pt.numpy().view(np.uint32)
                    pending[slot] = None
                end = min(n, start + self.chunk)
                stream_ctx = (
                    self.torch.npu.stream(self.streams[slot])
                    if self.is_npu
                    else self.torch.cuda.stream(self.streams[slot])
                )
                with stream_ctx:
                    res = self._compute_chunk(raw_all[start:end], radius, unknown)
                pending[slot] = (start, end, res)
                slot ^= 1
            for s_idx in (0, 1):
                if pending[s_idx] is not None:
                    self.streams[s_idx].synchronize()
                    ps, pe, pt = pending[s_idx]
                    out_buf[ps:pe] = pt.numpy().view(np.uint32)


_QNN_PLUGIN_REGISTERED = False


def _ensure_qnn_plugin(ort):
    """Register onnxruntime-qnn 2.x plugin EP if installed; returns list of QNN NPU ep_devices."""
    global _QNN_PLUGIN_REGISTERED
    try:
        import onnxruntime_qnn
    except ImportError:
        return []
    if not _QNN_PLUGIN_REGISTERED and hasattr(ort, "register_execution_provider_library"):
        ep_name = onnxruntime_qnn.get_ep_name() if hasattr(onnxruntime_qnn, "get_ep_name") else "QNNExecutionProvider"
        lib_path = onnxruntime_qnn.get_library_path()
        try:
            ort.register_execution_provider_library(ep_name, lib_path)
        except Exception:
            pass
        _QNN_PLUGIN_REGISTERED = True
    if hasattr(ort, "get_ep_devices"):
        devs = [d for d in ort.get_ep_devices() if "QNN" in d.ep_name]
        npu_devs = [d for d in devs if getattr(d.device, "type", None) == getattr(ort, "OrtHardwareDeviceType", None).NPU] if hasattr(ort, "OrtHardwareDeviceType") else []
        return npu_devs or devs
    return []


# =============================================================================
# Backend 2: ONNX Runtime QNN / DirectML / CPU
# =============================================================================
class OnnxNpuBackend:
    def __init__(self, provider: str, codes: np.ndarray, labels: np.ndarray, width: int, precision: str):
        import onnxruntime as ort

        self.width = width
        self.count = len(codes)
        self.k_pad = pad16(width * 4)
        self.m_pad = pad16(max(self.count, 2))
        self.codes_np = codes.astype(np.uint64)
        self.labels_np = labels.astype(np.uint32)

        if provider == "QNNExecutionProvider":
            # S_U8 is 1 byte/element (no 4B FP32/INT32 intermediate!), so we can fit 4x larger
            # batches inside Hexagon HTP's 8 MiB VTCM SRAM -> 4x fewer sess.run() calls!
            self.mode = "qdq_u8" if precision == "int8" else "fp16"
            self.np_dtype = np.uint8 if self.mode == "qdq_u8" else np.float16
            self.batch_n = max(256, min(8192, (4_194_304 // self.m_pad) & ~15))
        elif provider in ("DmlExecutionProvider", "CUDAExecutionProvider"):
            self.mode = "fp16" if precision != "fp32" else "fp32"
            self.np_dtype = np.float16 if self.mode == "fp16" else np.float32
            self.batch_n = 16384
        else:
            self.mode = "fp32"
            self.np_dtype = np.float32
            self.batch_n = 16384

        self.lut = build_byte_lut(self.np_dtype)
        self.q_buf = np.zeros((self.batch_n, self.k_pad), dtype=self.np_dtype)
        refs_row = unpack_keys_onehot_np(codes, width, self.k_pad, self.lut)
        refs_t = np.zeros((self.k_pad, self.m_pad), dtype=self.np_dtype)
        refs_t[:, : self.count] = refs_row.T
        model_bytes = build_matmul_argmax_onnx(refs_t, self.batch_n, mode=self.mode)

        # Precompute exact close-neighbor map (distance <= 2*r) lazily per radius for O(1)
        # tie-free certification: if barcode i1 has no neighbor within 2*radius, any match
        # within `radius` to i1 is mathematically guaranteed unique without scanning!
        self._neighbor_cache = {}
        self._refs_f32 = refs_row.astype(np.float32)

        sess_opts = ort.SessionOptions()
        sess_opts.graph_optimization_level = ort.GraphOptimizationLevel.ORT_ENABLE_ALL
        if provider == "QNNExecutionProvider":
            qnn_opts = {
                "htp_performance_mode": "burst",
                "htp_graph_finalization_optimization_mode": "3",
                "enable_htp_fp16_precision": "0" if self.mode == "qdq_u8" else "1",
            }
            ep_devs = _ensure_qnn_plugin(ort)
            if ep_devs and hasattr(sess_opts, "add_provider_for_devices"):
                sess_opts.add_provider_for_devices(ep_devs, qnn_opts)
                self.sess = ort.InferenceSession(model_bytes, sess_options=sess_opts)
            else:
                qnn_opts["backend_path"] = os.environ.get("SEGPE_QNN_BACKEND", "QnnHtp.dll")
                self.sess = ort.InferenceSession(model_bytes, sess_options=sess_opts, providers=[provider], provider_options=[qnn_opts])
        else:
            self.sess = ort.InferenceSession(model_bytes, sess_options=sess_opts, providers=[provider])

    def _get_close_neighbors(self, radius: int):
        """For each barcode i, find all barcodes j != i with Hamming distance <= 2*radius
        and different label (or identical sequence). Cached once per radius."""
        cached = self._neighbor_cache.get(radius)
        if cached is not None:
            return cached
        min_sim = self.width - 2 * radius
        has_nb = np.zeros(self.count, dtype=bool)
        nb_map = {}
        # Compute pairwise similarity in small blocks to keep RAM tiny
        blk = 512
        for s in range(0, self.count, blk):
            e = min(self.count, s + blk)
            sim = self._refs_f32[s:e] @ self._refs_f32.T
            rows, cols = np.nonzero(sim >= min_sim)
            for r_off, c in zip(rows, cols):
                i = s + int(r_off)
                j = int(c)
                if i != j and self.labels_np[i] != self.labels_np[j]:
                    has_nb[i] = True
                    nb_map.setdefault(i, []).append(j)
        nb_arrays = {i: (self.codes_np[np.array(js)], self.labels_np[np.array(js)]) for i, js in nb_map.items()}
        cached = (has_nb, nb_arrays)
        self._neighbor_cache[radius] = cached
        return cached

    def resolve(self, keys: np.ndarray, radius: int, unknown: int, out_buf: np.ndarray):
        n = keys.shape[0]
        if n == 0:
            return
        has_nb, nb_arrays = self._get_close_neighbors(radius)
        q_buf = self.q_buf
        k_used = self.width * 4
        n_bytes = (self.width + 3) // 4
        for start in range(0, n, self.batch_n):
            end = min(n, start + self.batch_n)
            ln = end - start
            raw_b = keys[start:end].view(np.uint8).reshape(ln, 8)[:, :n_bytes]
            if k_used == self.k_pad and n_bytes * 16 == self.k_pad:
                q_buf[:ln] = self.lut[raw_b].reshape(ln, self.k_pad)
            else:
                q_buf[:ln] = unpack_keys_onehot_np(keys[start:end], self.width, self.k_pad, self.lut)
            if ln < self.batch_n:
                q_buf[ln:] = 0
            s1_raw, i1_all = self.sess.run(["S1", "I1"], {"Q": q_buf})
            s1 = s1_raw[:ln].astype(np.int32) if self.mode == "qdq_u8" else np.rint(s1_raw[:ln]).astype(np.int32)
            i1 = np.clip(i1_all[:ln], 0, self.count - 1)
            l1 = self.labels_np[i1]
            ok = (self.width - s1 <= radius) & (i1_all[:ln] < self.count)
            res = np.where(ok, l1, np.uint32(unknown))
            # Check ties ONLY for non-exact hits whose winning barcode has a neighbor within 2*radius!
            if radius > 0:
                check_pos = np.nonzero(ok & (s1 < self.width) & has_nb[i1])[0]
                for pos in check_pos:
                    idx1 = int(i1[pos])
                    key = np.uint64(keys[start + pos])
                    best_dist = self.width - int(s1[pos])
                    nb_codes, nb_labels = nb_arrays[idx1]
                    xor = nb_codes ^ key
                    diff = (xor | (xor >> np.uint64(1))) & np.uint64(0x5555555555555555)
                    dists = np.unpackbits(diff.view(np.uint8).reshape(-1, 8), axis=1).sum(axis=1)
                    tied_nb = nb_labels[dists == best_dist]
                    if tied_nb.size > 0:
                        win_l = min(int(l1[pos]), int(tied_nb.min()))
                        res[pos] = np.uint32(win_l | (1 << 16))
            out_buf[start:end] = res


def select_backend(codes: np.ndarray, labels: np.ndarray, width: int):
    req = os.environ.get("SEGPE_NPU_BACKEND", "auto").strip().lower()
    precision = os.environ.get("SEGPE_NPU_PRECISION", "int8").strip().lower()

    if req in ("auto", "ascend-torch"):
        try:
            import torch_npu  # noqa: F401
            import torch
            if torch.npu.is_available():
                return TorchBackend("npu:0", codes, labels, width, precision), "ascend-torch"
        except Exception:
            if req == "ascend-torch":
                raise

    if req in ("auto", "qnn"):
        try:
            import onnxruntime as ort
            qnn_devs = _ensure_qnn_plugin(ort)
            if qnn_devs or "QNNExecutionProvider" in ort.get_available_providers():
                return OnnxNpuBackend("QNNExecutionProvider", codes, labels, width, precision), "qnn-htp"
        except Exception:
            if req == "qnn":
                raise

    if req in ("auto", "onnx-dml"):
        try:
            import onnxruntime as ort
            if "DmlExecutionProvider" in ort.get_available_providers():
                return OnnxNpuBackend("DmlExecutionProvider", codes, labels, width, precision), "onnx-dml"
        except Exception:
            if req == "onnx-dml":
                raise

    if req in ("auto", "cuda"):
        try:
            import torch
            if torch.cuda.is_available():
                return TorchBackend("cuda:0", codes, labels, width, precision), "cuda"
        except Exception:
            if req == "cuda":
                raise

    if req in ("auto", "onnx-cpu"):
        try:
            import onnxruntime as ort
            if "CPUExecutionProvider" in ort.get_available_providers():
                return OnnxNpuBackend("CPUExecutionProvider", codes, labels, width, "fp32"), "onnx-cpu"
        except Exception:
            if req == "onnx-cpu":
                raise

    return TorchBackend("cpu", codes, labels, width, "fp32"), "torch-cpu"


def run(reader, writer):
    count, width = struct.unpack("<II", reader.read(8))
    codes = np.frombuffer(reader.read(count * 8), dtype="<u8").copy()
    labels = np.frombuffer(reader.read(count * 4), dtype="<u4").copy()
    backend, name = select_backend(codes, labels, width)
    sys.stderr.write(f"[segpe-npu] active backend: {name} (count={count}, width={width})\n")
    sys.stderr.flush()

    shm_path = os.environ.get("SEGPE_NPU_SHM", "")
    shm_cap = int(os.environ.get("SEGPE_NPU_SHM_CAP", "0"))
    shm_file = None
    shm_mm = None
    if shm_path and shm_cap > 0:
        shm_file = open(shm_path, "r+b")
        shm_mm = mmap.mmap(shm_file.fileno(), shm_cap * 12)

    writer.write(b"SGP2")
    writer.flush()

    keys = None
    out_buf = None
    try:
        while header := reader.read(12):
            n, radius, unknown = struct.unpack("<III", header)
            if shm_mm is not None and n <= shm_cap:
                keys = np.frombuffer(shm_mm, dtype="<u8", count=n, offset=0)
                out_buf = np.frombuffer(shm_mm, dtype="<u4", count=n, offset=shm_cap * 8)
                backend.resolve(keys, radius, unknown, out_buf)
                keys = None
                out_buf = None
                writer.write(b"OK\x00\x00")
                writer.flush()
            else:
                keys = np.frombuffer(reader.read(n * 8), dtype="<u8")
                out_buf = np.empty(n, dtype="<u4")
                backend.resolve(keys, radius, unknown, out_buf)
                writer.write(out_buf.tobytes())
                writer.flush()
    finally:
        keys = None
        out_buf = None
        if shm_mm is not None:
            shm_mm.close()
        if shm_file is not None:
            shm_file.close()


if __name__ == "__main__":
    run(sys.stdin.buffer, protocol)
