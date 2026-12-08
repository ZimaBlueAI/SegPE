//! NPU accelerator bridge for anchored barcode matching.
//!
//! Supports two runtime paths:
//!  1. Native CANN ACL shared library (`libsegpe_ascend.so` loaded dynamically on Unix).
//!  2. Zero-copy shared-memory (`memmap2`) worker supporting PyTorch NPU/CUDA,
//!     ONNX Runtime QNN/DirectML, and CPU fallback.

use memmap2::MmapMut;
use std::fs::OpenOptions;
use std::io::{Read, Write};
use std::path::PathBuf;
use std::process::{Child, Command, Stdio};
use std::sync::Mutex;

const SHM_CAPACITY_READS: usize = 65_536;

/// Unified NPU accelerator handle (native CANN ACL or zero-copy mmap worker).
pub struct Ascend(AscendBackend);

enum AscendBackend {
    #[cfg(unix)]
    NativeAcl(NativeAclHandle),
    ShmWorker(Mutex<ShmWorkerState>),
}

struct ShmWorkerState {
    child: Child,
    shm: MmapMut,
    shm_path: PathBuf,
    cap: usize,
}

#[cfg(unix)]
struct NativeAclHandle {
    _lib: *mut core::ffi::c_void,
    handle: *mut core::ffi::c_void,
    resolve_fn: unsafe extern "C" fn(
        *mut core::ffi::c_void,
        *const u64,
        u32,
        u32,
        u32,
        *mut u32,
    ) -> i32,
    destroy_fn: unsafe extern "C" fn(*mut core::ffi::c_void),
    lock: Mutex<()>,
}

#[cfg(unix)]
unsafe impl Send for NativeAclHandle {}
#[cfg(unix)]
unsafe impl Sync for NativeAclHandle {}

#[cfg(unix)]
impl NativeAclHandle {
    fn try_load(codes: &[u64], labels: &[u32], width: usize) -> Option<Self> {
        use std::ffi::CString;

        extern "C" {
            fn dlopen(filename: *const core::ffi::c_char, flag: i32) -> *mut core::ffi::c_void;
            fn dlsym(
                handle: *mut core::ffi::c_void,
                symbol: *const core::ffi::c_char,
            ) -> *mut core::ffi::c_void;
            fn dlclose(handle: *mut core::ffi::c_void) -> i32;
        }
        const RTLD_NOW: i32 = 2;

        let req = std::env::var("SEGPE_NPU_BACKEND").unwrap_or_else(|_| "auto".into());
        if req != "auto" && req != "ascend-acl" {
            return None;
        }

        let mut candidates = Vec::new();
        if let Ok(p) = std::env::var("SEGPE_ASCEND_LIB") {
            candidates.push(p);
        }
        if let Ok(exe) = std::env::current_exe() {
            if let Some(dir) = exe.parent() {
                candidates.push(dir.join("libsegpe_ascend.so").to_string_lossy().into_owned());
            }
        }
        candidates.push("libsegpe_ascend.so".to_string());

        for path in candidates {
            let Ok(cpath) = CString::new(path.as_str()) else {
                continue;
            };
            let lib = unsafe { dlopen(cpath.as_ptr(), RTLD_NOW) };
            if lib.is_null() {
                continue;
            }
            let sym_create = unsafe { dlsym(lib, c"segpe_ascend_create".as_ptr()) };
            let sym_resolve = unsafe { dlsym(lib, c"segpe_ascend_resolve".as_ptr()) };
            let sym_destroy = unsafe { dlsym(lib, c"segpe_ascend_destroy".as_ptr()) };
            if sym_create.is_null() || sym_resolve.is_null() || sym_destroy.is_null() {
                unsafe { dlclose(lib) };
                continue;
            }
            type CreateFn = unsafe extern "C" fn(*const u64, *const u32, u32, u32, i32) -> *mut core::ffi::c_void;
            let create_fn: CreateFn = unsafe { core::mem::transmute(sym_create) };
            let device_id: i32 = std::env::var("SEGPE_NPU_DEVICE")
                .ok()
                .and_then(|s| s.parse().ok())
                .unwrap_or(0);
            let handle = unsafe {
                create_fn(
                    codes.as_ptr(),
                    labels.as_ptr(),
                    codes.len() as u32,
                    width as u32,
                    device_id,
                )
            };
            if handle.is_null() {
                unsafe { dlclose(lib) };
                continue;
            }
            log::info!("Native zero-Python CANN ACL NPU kernel active ({})", path);
            return Some(NativeAclHandle {
                _lib: lib,
                handle,
                resolve_fn: unsafe { core::mem::transmute(sym_resolve) },
                destroy_fn: unsafe { core::mem::transmute(sym_destroy) },
                lock: Mutex::new(()),
            });
        }
        None
    }
}

#[cfg(unix)]
impl Drop for NativeAclHandle {
    fn drop(&mut self) {
        unsafe { (self.destroy_fn)(self.handle) };
    }
}

fn default_python() -> std::ffi::OsString {
    if let Some(p) = std::env::var_os("SEGPE_PYTHON") {
        return p;
    }
    if cfg!(windows) {
        "python".into()
    } else {
        "python3".into()
    }
}

impl Ascend {
    pub fn new(codes: &[u64], labels: &[u32], width: usize) -> std::io::Result<Self> {
        #[cfg(unix)]
        if let Some(native) = NativeAclHandle::try_load(codes, labels, width) {
            return Ok(Self(AscendBackend::NativeAcl(native)));
        }

        // Create zero-copy shared-memory file for fast IPC (65k reads * 12 bytes = 768 KiB)
        let cap = SHM_CAPACITY_READS;
        let shm_path = std::env::temp_dir().join(format!(
            "segpe_npu_shm_{}_{}.bin",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .map(|d| d.as_nanos())
                .unwrap_or(0)
        ));
        let file = OpenOptions::new()
            .read(true)
            .write(true)
            .create(true)
            .truncate(true)
            .open(&shm_path)?;
        file.set_len((cap * 12) as u64)?;
        let shm = unsafe { MmapMut::map_mut(&file)? };

        let mut child = Command::new(default_python())
            .args(["-u", "-c", include_str!("ascend_worker.py")])
            .env("SEGPE_NPU_SHM", &shm_path)
            .env("SEGPE_NPU_SHM_CAP", cap.to_string())
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .spawn()?;

        {
            let pipe = child.stdin.as_mut().unwrap();
            pipe.write_all(&(codes.len() as u32).to_le_bytes())?;
            pipe.write_all(&(width as u32).to_le_bytes())?;
            let mut refs = Vec::with_capacity(12 * codes.len());
            for key in codes {
                refs.extend(key.to_le_bytes());
            }
            for label in labels {
                refs.extend(label.to_le_bytes());
            }
            pipe.write_all(&refs)?;
            pipe.flush()?;
        }

        let mut ready = [0; 4];
        child.stdout.as_mut().unwrap().read_exact(&mut ready)?;
        if &ready != b"SGP2" && &ready != b"SGP1" {
            let _ = std::fs::remove_file(&shm_path);
            return Err(std::io::Error::other("invalid NPU worker response"));
        }

        Ok(Self(AscendBackend::ShmWorker(Mutex::new(ShmWorkerState {
            child,
            shm,
            shm_path,
            cap,
        }))))
    }

    pub fn resolve(&self, keys: &[u64], radius: u32, unknown: u32) -> std::io::Result<Vec<u32>> {
        if keys.is_empty() {
            return Ok(Vec::new());
        }
        match &self.0 {
            #[cfg(unix)]
            AscendBackend::NativeAcl(acl) => {
                let _g = acl
                    .lock
                    .lock()
                    .map_err(|_| std::io::Error::other("native NPU lock poisoned"))?;
                let mut out = vec![0u32; keys.len()];
                let rc = unsafe {
                    (acl.resolve_fn)(
                        acl.handle,
                        keys.as_ptr(),
                        keys.len() as u32,
                        radius,
                        unknown,
                        out.as_mut_ptr(),
                    )
                };
                if rc != 0 {
                    return Err(std::io::Error::other(format!(
                        "native CANN ACL kernel error code {}",
                        rc
                    )));
                }
                Ok(out)
            }
            AscendBackend::ShmWorker(mtx) => {
                let mut st = mtx
                    .lock()
                    .map_err(|_| std::io::Error::other("NPU worker unavailable"))?;
                let mut results = vec![0u32; keys.len()];
                let cap = st.cap;
                for (chunk_idx, chunk) in keys.chunks(cap).enumerate() {
                    let n = chunk.len();
                    // Zero-copy write u64 keys into shared mmap
                    let key_bytes: &[u8] = unsafe {
                        core::slice::from_raw_parts(chunk.as_ptr() as *const u8, n * 8)
                    };
                    st.shm[..n * 8].copy_from_slice(key_bytes);

                    // Send 12-byte control header
                    let mut hdr = [0u8; 12];
                    hdr[0..4].copy_from_slice(&(n as u32).to_le_bytes());
                    hdr[4..8].copy_from_slice(&radius.to_le_bytes());
                    hdr[8..12].copy_from_slice(&unknown.to_le_bytes());
                    let stdin = st.child.stdin.as_mut().unwrap();
                    stdin.write_all(&hdr)?;
                    stdin.flush()?;

                    // Wait for 4-byte completion ack
                    let mut ack = [0u8; 4];
                    st.child.stdout.as_mut().unwrap().read_exact(&mut ack)?;
                    if &ack != b"OK\x00\x00" {
                        return Err(std::io::Error::other("NPU worker returned invalid ack"));
                    }

                    // Zero-copy read u32 results from shared mmap
                    let out_off = cap * 8;
                    let dst_start = chunk_idx * cap;
                    let dst_bytes: &mut [u8] = unsafe {
                        core::slice::from_raw_parts_mut(
                            results[dst_start..dst_start + n].as_mut_ptr() as *mut u8,
                            n * 4,
                        )
                    };
                    dst_bytes.copy_from_slice(&st.shm[out_off..out_off + n * 4]);
                }
                Ok(results)
            }
        }
    }
}

impl Drop for ShmWorkerState {
    fn drop(&mut self) {
        drop(self.child.stdin.take());
        let _ = self.child.wait();
        let _ = std::fs::remove_file(&self.shm_path);
    }
}
