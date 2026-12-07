use cudarc::driver::{
    CudaContext, CudaFunction, CudaSlice, CudaStream, LaunchConfig, PushKernelArg,
};
use cudarc::nvrtc::Ptx;
use std::sync::Arc;

// Each thread resolves one packed barcode. Labels and ties use the CPU rule.
pub struct CudaPanel {
    stream: Arc<CudaStream>,
    function: CudaFunction,
    codes: CudaSlice<u64>,
    labels: CudaSlice<u32>,
}

type Error = Box<dyn std::error::Error>;

impl CudaPanel {
    pub fn new(codes: &[u64], labels: &[u32]) -> Result<Self, Error> {
        if !unsafe { cudarc::driver::sys::is_culib_present() } {
            return Err("CUDA driver library unavailable".into());
        }
        let ctx = CudaContext::new(0)?;
        let stream = ctx.default_stream();
        let module = ctx.load_module(Ptx::from_src(include_str!("barcode.ptx")))?;
        Ok(Self {
            function: module.load_function("resolve")?,
            codes: stream.clone_htod(codes)?,
            labels: stream.clone_htod(labels)?,
            stream,
        })
    }

    pub fn resolve(&self, reads: &[u64], radius: u32, unknown: u32) -> Result<Vec<u32>, Error> {
        let n = u32::try_from(reads.len())?;
        let count = u32::try_from(self.codes.len())?;
        if n == 0 {
            return Ok(Vec::new());
        }
        let keys = self.stream.clone_htod(reads)?;
        let mut out = self.stream.alloc_zeros::<u32>(reads.len())?;
        let mut launch = self.stream.launch_builder(&self.function);
        launch
            .arg(&keys)
            .arg(&mut out)
            .arg(&self.codes)
            .arg(&self.labels)
            .arg(&n)
            .arg(&count)
            .arg(&radius)
            .arg(&unknown);
        // The kernel bounds every read/output access by n and every reference by count.
        unsafe {
            launch.launch(LaunchConfig::for_num_elems(n))?;
        }
        Ok(self.stream.clone_dtoh(&out)?)
    }
}
