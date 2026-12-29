//! Bounded XDR primitives for binary trajectory formats.
use std::io::{self, Read, Seek, SeekFrom};

#[derive(Debug)]
#[non_exhaustive]
pub enum XdrError {
    Io(io::Error),
    Truncated,
    Limit,
    Invalid,
}

pub struct XdrReader<R> {
    inner: R,
    consumed: u64,
    max_bytes: u64,
}

impl<R: Read> XdrReader<R> {
    pub fn consumed(&self) -> u64 {
        self.consumed
    }
    pub fn remaining_budget(&self) -> u64 {
        self.max_bytes.saturating_sub(self.consumed)
    }
    pub fn new(inner: R, max_bytes: u64) -> Self {
        Self {
            inner,
            consumed: 0,
            max_bytes,
        }
    }

    fn exact(&mut self, bytes: &mut [u8]) -> Result<(), XdrError> {
        let next = self
            .consumed
            .checked_add(bytes.len() as u64)
            .ok_or(XdrError::Limit)?;
        if next > self.max_bytes {
            return Err(XdrError::Limit);
        }
        self.inner.read_exact(bytes).map_err(|e| {
            if e.kind() == io::ErrorKind::UnexpectedEof {
                XdrError::Truncated
            } else {
                XdrError::Io(e)
            }
        })?;
        self.consumed = next;
        Ok(())
    }

    /// Clean EOF is allowed only before the first byte of a new record.
    pub fn first_i32(&mut self) -> Result<Option<i32>, XdrError> {
        let mut first = [0];
        loop {
            match self.inner.read(&mut first) {
                Ok(0) => return Ok(None),
                Ok(_) => break,
                Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                Err(e) => return Err(XdrError::Io(e)),
            }
        }
        if self.consumed >= self.max_bytes {
            return Err(XdrError::Limit);
        }
        self.consumed += 1;
        let mut rest = [0; 3];
        self.exact(&mut rest)?;
        Ok(Some(i32::from_be_bytes([
            first[0], rest[0], rest[1], rest[2],
        ])))
    }

    pub fn i32(&mut self) -> Result<i32, XdrError> {
        let mut b = [0; 4];
        self.exact(&mut b)?;
        Ok(i32::from_be_bytes(b))
    }
    pub fn real(&mut self, width: usize) -> Result<f64, XdrError> {
        match width {
            4 => {
                let mut b = [0; 4];
                self.exact(&mut b)?;
                Ok(f32::from_be_bytes(b) as f64)
            }
            8 => {
                let mut b = [0; 8];
                self.exact(&mut b)?;
                Ok(f64::from_be_bytes(b))
            }
            _ => Err(XdrError::Invalid),
        }
    }
    pub fn opaque(&mut self, length: usize, max: usize) -> Result<Vec<u8>, XdrError> {
        if length > max {
            return Err(XdrError::Limit);
        }
        let padded = length.checked_add(3).ok_or(XdrError::Limit)? & !3;
        let mut data = vec![0; padded];
        self.exact(&mut data)?;
        if data[length..].iter().any(|&b| b != 0) {
            return Err(XdrError::Invalid);
        }
        data.truncate(length);
        Ok(data)
    }
}

impl<R: Read + Seek> XdrReader<R> {
    /// Skip padded opaque data. The final word is read so that truncation and
    /// non-zero padding are still detected; the rest is skipped by seeking.
    pub fn skip_opaque(&mut self, length: usize) -> Result<(), XdrError> {
        let padded = length.checked_add(3).ok_or(XdrError::Limit)? & !3;
        if padded as u64 > self.remaining_budget() {
            return Err(XdrError::Limit);
        }
        if padded == 0 {
            return Ok(());
        }
        let jump = padded as u64 - 4;
        self.inner
            .seek(SeekFrom::Current(jump as i64))
            .map_err(XdrError::Io)?;
        self.consumed += jump;
        let mut last = [0; 4];
        self.exact(&mut last)?;
        if last[4 - (padded - length)..].iter().any(|&b| b != 0) {
            return Err(XdrError::Invalid);
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn xdr_limits_padding_and_truncation() {
        let mut r = XdrReader::new(&b"\0\0\0\x03abc\0"[..], 8);
        assert_eq!(r.first_i32().unwrap(), Some(3));
        assert_eq!(r.opaque(3, 3).unwrap(), b"abc");
        assert!(matches!(r.first_i32(), Ok(None)));
        let mut r = XdrReader::new(&b"\0\0"[..], 100);
        assert!(matches!(r.first_i32(), Err(XdrError::Truncated)));
        let mut r = XdrReader::new(&b"abc\x01"[..], 100);
        assert!(matches!(r.opaque(3, 3), Err(XdrError::Invalid)));
        let mut r = XdrReader::new(&b"\x3f\x80\0\0"[..], 100);
        assert_eq!(r.real(4).unwrap(), 1.0);
        assert!(matches!(r.i32(), Err(XdrError::Truncated)));
        let mut r = XdrReader::new(&b""[..], 100);
        assert_eq!(r.first_i32().unwrap(), None);
    }
}
