"""Record offsets for common well-formed supplier inputs."""
import os
from array import array


def identity(path):
    st = os.stat(path)
    return st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns, st.st_ctime_ns


def offsets(path, kind, title_line=False):
    """Return offsets and header, or None when streaming is needed."""
    positions = array("Q")
    header = b''
    in_record = False
    start = 0
    tags = 0
    try:
        with open(path, 'rb') as source:
            while True:
                pos = source.tell()
                line = source.readline((1 << 20) + 1)
                if not line:
                    if kind == 'tdt' and in_record:
                        positions.extend((start, pos - start))
                    break
                if len(line) > 1 << 20:
                    return None
                text = line.decode('utf-8')
                if kind == 'smi':
                    if text.startswith('#') or not text.strip():
                        continue
                    if title_line and not header:
                        # Quoted malformed headers stop the streaming parser.
                        if '"' in text:
                            return None
                        header = line if line.endswith(b'\n') else line + b'\n'
                        continue
                    positions.extend((pos, len(line)))
                else:
                    if not in_record:
                        if not text.strip():
                            continue
                        if not text.startswith('$SMI<') or '>' not in text:
                            return None
                        start = pos
                        tags = 1
                        in_record = True
                    elif text.startswith('|'):
                        positions.extend((start, source.tell() - start))
                        in_record = False
                    elif text.strip():
                        tags += 1
                        if (tags > 10_000 or '<' not in text or
                                text.rfind('>') < text.find('<') or
                                text.split('<', 1)[0].strip() in ('2D', '3D')):
                            return None
                if len(positions) >= 200_000:
                    return None
    except UnicodeDecodeError:
        return None
    return positions, header


def read(path, position):
    with open(path, 'rb') as source:
        source.seek(position[0])
        return source.read(position[1])
