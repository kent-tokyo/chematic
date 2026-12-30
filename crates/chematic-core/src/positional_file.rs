//! Reading a file at a position this process keeps, not the one the operating
//! system keeps.
//!
//! A child made by `fork` shares the file position of every open file with its
//! parent and siblings. A seek followed by a read can then return the bytes of
//! a place another process seeked to in between, without any error. These
//! reads name the offset themselves, so they cannot be moved.
//!
//! Elsewhere than Unix and Windows the standard seek and read are used; those
//! targets have no `fork`.

use std::borrow::Borrow;
use std::fs::File;
use std::io::{self, Read, Seek, SeekFrom};

/// A reader over a seekable file with its own position. `F` is a `File` or a
/// reference to one.
#[derive(Debug)]
pub struct PositionalFile<F: Borrow<File> = File> {
    file: F,
    position: u64,
}

impl<F: Borrow<File>> PositionalFile<F> {
    /// Read `file` from its start, leaving the file's own position alone.
    pub fn new(file: F) -> Self {
        Self { file, position: 0 }
    }

    /// The underlying file.
    pub fn file(&self) -> &File {
        self.file.borrow()
    }
}

#[cfg(unix)]
fn read_at(file: &File, buffer: &mut [u8], offset: u64) -> io::Result<usize> {
    std::os::unix::fs::FileExt::read_at(file, buffer, offset)
}

#[cfg(windows)]
fn read_at(file: &File, buffer: &mut [u8], offset: u64) -> io::Result<usize> {
    std::os::windows::fs::FileExt::seek_read(file, buffer, offset)
}

#[cfg(not(any(unix, windows)))]
fn read_at(mut file: &File, buffer: &mut [u8], offset: u64) -> io::Result<usize> {
    file.seek(SeekFrom::Start(offset))?;
    file.read(buffer)
}

impl<F: Borrow<File>> Read for PositionalFile<F> {
    fn read(&mut self, buffer: &mut [u8]) -> io::Result<usize> {
        let read = read_at(self.file.borrow(), buffer, self.position)?;
        self.position += read as u64;
        Ok(read)
    }
}

impl<F: Borrow<File>> Seek for PositionalFile<F> {
    fn seek(&mut self, to: SeekFrom) -> io::Result<u64> {
        let target = match to {
            SeekFrom::Start(offset) => Some(offset),
            SeekFrom::Current(step) => self.position.checked_add_signed(step),
            SeekFrom::End(step) => self
                .file
                .borrow()
                .metadata()?
                .len()
                .checked_add_signed(step),
        };
        self.position = target
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "seek outside the file"))?;
        Ok(self.position)
    }
}

#[cfg(all(test, any(unix, windows)))]
mod tests {
    use super::*;
    use std::io::Write;

    #[test]
    fn a_shared_file_position_does_not_move_a_read() {
        let path = std::env::temp_dir().join(format!(
            "chematic-positional-{}-{:?}",
            std::process::id(),
            std::thread::current().id()
        ));
        File::create(&path)
            .unwrap()
            .write_all(b"0123456789")
            .unwrap();
        let file = File::open(&path).unwrap();
        // A duplicated handle shares the position, as a forked child's does.
        let mut other = file.try_clone().unwrap();
        let mut reader = PositionalFile::new(&file);
        reader.seek(SeekFrom::Start(2)).unwrap();
        other.seek(SeekFrom::Start(7)).unwrap();
        let mut two = [0; 2];
        reader.read_exact(&mut two).unwrap();
        assert_eq!(&two, b"23");
        assert_eq!(reader.seek(SeekFrom::Current(1)).unwrap(), 5);
        assert_eq!(reader.seek(SeekFrom::End(-1)).unwrap(), 9);
        assert!(reader.seek(SeekFrom::Current(-10)).is_err());
        std::fs::remove_file(path).unwrap();
    }
}
