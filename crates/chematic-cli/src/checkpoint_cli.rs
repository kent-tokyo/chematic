//! What `--checkpoint` / `--resume` of `validate` and `convert --checked`
//! share. The protocol is modelled in `formal/tla/Resume.tla`.

use std::fs::File;
use std::io::{Read, Write};
use std::path::Path;

/// The destination recorded in a checkpoint: resolved, so that it does not
/// depend on the working directory of the resumed run.
pub(crate) fn output_identity(path: Option<&Path>) -> Result<Option<Vec<u8>>, String> {
    let Some(path) = path else { return Ok(None) };
    let resolved = if path.exists() {
        std::fs::canonicalize(path).map_err(|e| format!("{}: {e}", path.display()))?
    } else {
        if std::fs::symlink_metadata(path).is_ok() {
            return Err(format!("{}: cannot resolve destination", path.display()));
        }
        let parent = parent_of(path);
        let filename = path
            .file_name()
            .ok_or_else(|| format!("{}: invalid destination", path.display()))?;
        std::fs::canonicalize(parent)
            .map_err(|e| format!("{}: {e}", parent.display()))?
            .join(filename)
    };
    path_identity_bytes(&resolved).map(Some)
}

pub(crate) fn path_identity_bytes(path: &Path) -> Result<Vec<u8>, String> {
    #[cfg(unix)]
    {
        use std::os::unix::ffi::OsStrExt;
        Ok(path.as_os_str().as_bytes().to_vec())
    }
    #[cfg(windows)]
    {
        use std::os::windows::ffi::OsStrExt;
        Ok(path
            .as_os_str()
            .encode_wide()
            .flat_map(u16::to_le_bytes)
            .collect())
    }
    #[cfg(not(any(unix, windows)))]
    {
        path.to_str()
            .map(|s| s.as_bytes().to_vec())
            .ok_or_else(|| format!("{}: destination path cannot be encoded", path.display()))
    }
}

/// Hash the original file bytes, including compression, in bounded memory.
pub(crate) fn input_sha256(path: &Path) -> Result<String, String> {
    use sha2::{Digest, Sha256};
    let mut file = File::open(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let mut hash = Sha256::new();
    let mut buf = [0u8; 64 * 1024];
    loop {
        let n = file
            .read(&mut buf)
            .map_err(|e| format!("{}: {e}", path.display()))?;
        if n == 0 {
            break;
        }
        hash.update(&buf[..n]);
    }
    let digest = hash.finalize();
    Ok(digest.iter().map(|byte| format!("{byte:02x}")).collect())
}

/// Replace the checkpoint: a synced temporary file of a new name, then a
/// rename. An interrupted write leaves the earlier checkpoint in place.
///
/// The outputs the document describes must be synced first; otherwise a power
/// loss can keep the checkpoint and lose output it counts.
pub(crate) fn write_checkpoint(path: &Path, doc: &serde_json::Value) -> Result<(), String> {
    let error = |e: std::io::Error| format!("{}: {e}", path.display());
    let mut tmp = tempfile::NamedTempFile::new_in(parent_of(path)).map_err(error)?;
    tmp.write_all(doc.to_string().as_bytes()).map_err(error)?;
    tmp.as_file().sync_all().map_err(error)?;
    tmp.persist(path).map_err(|e| error(e.error))?;
    Ok(())
}

fn parent_of(path: &Path) -> &Path {
    path.parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."))
}
