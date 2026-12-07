use std::io::{Read, Write};
use std::process::{Child, Command, Stdio};
use std::sync::Mutex;

/// One persistent torch-npu worker owns the device and its resident reference panel.
pub struct Ascend(Mutex<Child>);

impl Ascend {
    pub fn new(codes: &[u64], labels: &[u32], width: usize) -> std::io::Result<Self> {
        let child =
            Command::new(std::env::var_os("SEGPE_PYTHON").unwrap_or_else(|| "python3".into()))
                .args(["-u", "-c", include_str!("ascend_worker.py")])
                .stdin(Stdio::piped())
                .stdout(Stdio::piped())
                .spawn()?;
        let mut worker = Self(Mutex::new(child));
        let child = worker.0.get_mut().unwrap();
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
        let mut ready = [0; 4];
        child.stdout.as_mut().unwrap().read_exact(&mut ready)?;
        if &ready != b"SGP1" {
            return Err(std::io::Error::other("invalid NPU worker response"));
        }
        Ok(worker)
    }

    pub fn resolve(&self, keys: &[u64], radius: u32, unknown: u32) -> std::io::Result<Vec<u32>> {
        let mut child = self
            .0
            .lock()
            .map_err(|_| std::io::Error::other("NPU worker unavailable"))?;
        let mut request = Vec::with_capacity(12 + 8 * keys.len());
        request.extend(
            u32::try_from(keys.len())
                .map_err(std::io::Error::other)?
                .to_le_bytes(),
        );
        request.extend(radius.to_le_bytes());
        request.extend(unknown.to_le_bytes());
        for key in keys {
            request.extend(key.to_le_bytes());
        }
        child.stdin.as_mut().unwrap().write_all(&request)?;
        let mut bytes = vec![0; 4 * keys.len()];
        child.stdout.as_mut().unwrap().read_exact(&mut bytes)?;
        Ok(bytes
            .chunks_exact(4)
            .map(|b| u32::from_le_bytes(b.try_into().unwrap()))
            .collect())
    }
}

impl Drop for Ascend {
    fn drop(&mut self) {
        if let Ok(child) = self.0.get_mut() {
            drop(child.stdin.take());
            let _ = child.wait();
        }
    }
}
