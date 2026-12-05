"""Read selected records from an indexed gzip SDF without parsing other records."""
import gzip
import io

from rdkit import Chem


def selected_records(archive, selected):
    """Yield (zero-based record index, molecule) for selected complete records.

    SDF framing is scanned for indexing, but only selected blocks are retained
    and deserialized. The caller must verify archive identity before use.
    """
    wanted = set(selected)
    if any(not isinstance(i, int) or isinstance(i, bool) or i < 0 for i in wanted):
        raise ValueError('record indices must be nonnegative integers')
    seen = set()
    index = 0
    current = bytearray()
    with gzip.open(archive, 'rb') as stream:
        for line in stream:
            if index in wanted:
                current.extend(line)
            if line.rstrip(b'\r\n') == b'$$$$':
                if index in wanted:
                    supplier = Chem.ForwardSDMolSupplier(io.BytesIO(bytes(current)), removeHs=False)
                    record = next(supplier, None)
                    if record is None or next(supplier, None) is not None:
                        raise ValueError(f'{index}: malformed selected SDF record')
                    seen.add(index)
                    yield index, record
                    current.clear()
                index += 1
    if current:
        raise ValueError('unterminated selected SDF record')
    if seen != wanted:
        raise ValueError(f'missing selected SDF indices: {sorted(wanted - seen)}')
