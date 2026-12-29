//! Numbers a solve will want again and not soon: in memory while they are few, and in a
//! file of the solve's own where they are many.
//!
//! A box of 64 waters has 8,768 functions, a matrix of it is 615 MB, and what the extrapolation remembers
//! is nine of them; the machine that is to solve it has 16 GB. What is written is read back to the
//! bit, so a solve's answer does not depend on where its numbers were.
//!
//! The files go where `PHYS_SPILL_DIR` says, or to the system's own place for such, and are gone when
//! they are let go of or the process ends, however it ends. Where one cannot be written the numbers
//! stay in memory.

use std::borrow::Cow;
use std::sync::atomic::{AtomicUsize, Ordering};

/// Bytes from which numbers go to a file: more than a half of 27 waters' matrix (55 MB), which has always
/// been held, and less than 64's.
static LEAST: AtomicUsize = AtomicUsize::new(128 << 20);

/// Other bytes from which numbers go to a file, for a test of that.
pub fn set_least_in_a_file(bytes: usize) -> usize {
    LEAST.swap(bytes, Ordering::SeqCst)
}

pub(super) struct Aside(Place);

enum Place {
    Here(Vec<f64>),
    #[cfg(not(target_arch = "wasm32"))]
    There(std::fs::File, usize),
}

impl Aside {
    pub(super) fn of(v: Vec<f64>) -> Aside {
        #[cfg(not(target_arch = "wasm32"))]
        if 8 * v.len() >= LEAST.load(Ordering::SeqCst) {
            match file::written(&v) {
                Ok(f) => return Aside(Place::There(f, v.len())),
                Err(e) => eprintln!("could not put {:.1} GB aside in a file ({e}); they stay in memory", v.len() as f64 * 8e-9),
            }
        }
        Aside(Place::Here(v))
    }

    pub(super) fn get(&self) -> Cow<'_, [f64]> {
        match &self.0 {
            Place::Here(v) => Cow::Borrowed(v),
            #[cfg(not(target_arch = "wasm32"))]
            Place::There(f, n) => Cow::Owned(file::read(f, *n)),
        }
    }

    pub(super) fn take(self) -> Vec<f64> {
        match self.0 {
            Place::Here(v) => v,
            #[cfg(not(target_arch = "wasm32"))]
            Place::There(f, n) => file::read(&f, n),
        }
    }
}

#[cfg(not(target_arch = "wasm32"))]
mod file {
    use std::fs::{File, OpenOptions};
    use std::io::{Read, Seek, SeekFrom, Write};
    use std::sync::atomic::{AtomicUsize, Ordering};

    const AT_ONCE: usize = 1 << 17;

    /// A file nobody else sees, which is gone with its handle.
    fn new() -> std::io::Result<File> {
        static COUNT: AtomicUsize = AtomicUsize::new(0);
        let dir = std::env::var_os("PHYS_SPILL_DIR").map_or_else(std::env::temp_dir, Into::into);
        let path = dir.join(format!("phys-kept-{}-{}", std::process::id(), COUNT.fetch_add(1, Ordering::Relaxed)));
        let mut o = OpenOptions::new();
        o.read(true).write(true).create_new(true);
        #[cfg(windows)]
        {
            use std::os::windows::fs::OpenOptionsExt;
            // GENERIC_READ, GENERIC_WRITE and DELETE; FILE_FLAG_DELETE_ON_CLOSE.
            o.access_mode(0x8000_0000 | 0x4000_0000 | 0x0001_0000).custom_flags(0x0400_0000);
        }
        let f = o.open(&path)?;
        #[cfg(not(windows))]
        std::fs::remove_file(&path)?;
        Ok(f)
    }

    pub fn written(v: &[f64]) -> std::io::Result<File> {
        let mut f = new()?;
        let mut bytes = Vec::with_capacity(8 * AT_ONCE);
        for some in v.chunks(AT_ONCE) {
            bytes.clear();
            some.iter().for_each(|x| bytes.extend_from_slice(&x.to_le_bytes()));
            f.write_all(&bytes)?;
        }
        Ok(f)
    }

    pub fn read(f: &File, n: usize) -> Vec<f64> {
        let mut f = f;
        let mut out = Vec::with_capacity(n);
        let mut bytes = vec![0u8; 8 * AT_ONCE];
        f.seek(SeekFrom::Start(0)).expect("a file of this process");
        while out.len() < n {
            let some = &mut bytes[..8 * AT_ONCE.min(n - out.len())];
            f.read_exact(some).expect("what this process wrote");
            out.extend(some.chunks_exact(8).map(|b| f64::from_le_bytes(b.try_into().expect("eight"))));
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numbers_come_back_from_a_file_as_they_were() {
        let v: Vec<f64> = (0..300_001).map(|i| (i as f64).sin() * 10f64.powi(i % 600 - 300)).collect();
        let kept = Aside(Place::There(file::written(&v).expect("a file"), v.len()));
        // Twice, and then for good.
        for _ in 0..2 {
            assert!(matches!(kept.get(), Cow::Owned(w) if w.iter().zip(&v).all(|(a, b)| a.to_bits() == b.to_bits()) && w.len() == v.len()));
        }
        assert_eq!(kept.take(), v);
        assert!(matches!(Aside::of(vec![1.0; 4]).0, Place::Here(_)));
    }
}
