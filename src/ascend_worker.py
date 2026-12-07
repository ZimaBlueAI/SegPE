"""Persistent Ascend barcode distance kernel for the Rust batch classifier."""
import os
import struct
import sys

if __name__ == "__main__":
    protocol = os.fdopen(os.dup(sys.stdout.fileno()), "wb")
    os.dup2(sys.stderr.fileno(), sys.stdout.fileno())

import numpy as np
import torch


def bases(keys, width):
    shifts = np.arange(width, dtype=np.uint64) * 2
    return ((keys[:, None] >> shifts) & 3).astype(np.int64)


def one_hot(keys, width, device):
    values = torch.from_numpy(bases(keys, width))
    return torch.nn.functional.one_hot(values, 4).flatten(1).to(device, torch.float16)


def run(device, reader, writer):
    count, width = struct.unpack("<II", reader.read(8))
    codes = np.frombuffer(reader.read(count * 8), dtype="<u8")
    labels = np.frombuffer(reader.read(count * 4), dtype="<u4")
    refs = one_hot(codes, width, device).T.contiguous()
    writer.write(b"SGP1")
    writer.flush()
    while header := reader.read(12):
        n, radius, unknown = struct.unpack("<III", header)
        keys = np.frombuffer(reader.read(n * 8), dtype="<u8")
        # Bound the size of the read-by-reference score matrix.
        chunk = max(1, min(4096, 1048576 // count))
        for start in range(0, n, chunk):
            matches = one_hot(keys[start:start + chunk], width, device) @ refs
            scores = matches.cpu().numpy()
            best = scores.max(axis=1, keepdims=True)
            winners = scores == best
            low = np.where(winners, labels, 65536).min(axis=1)
            high = np.where(winners, labels, 0).max(axis=1)
            values = np.where(width - best[:, 0] <= radius, low | ((low != high).astype(np.uint32) << 16), unknown)
            writer.write(values.astype("<u4").tobytes())
        writer.flush()


if __name__ == "__main__":
    import torch_npu

    run("npu:0", sys.stdin.buffer, protocol)
