//! Columnar Extended XYZ reading: one flat buffer per per-atom column instead
//! of one [`XyzValue`] list per atom, for callers that hand the data to array
//! libraries. Accepts and rejects the same input as [`parse_extxyz`].

use super::extxyz::{PropertyColumn, parse_extxyz_header};
use super::*;

/// Values of one per-atom column, `natoms * count` entries in row order.
#[derive(Debug, Clone, PartialEq)]
pub enum XyzColumnValues {
    Real(Vec<f64>),
    Integer(Vec<i64>),
    Logical(Vec<bool>),
    Str(Vec<String>),
}

/// One per-atom column beyond `species`/`pos`.
#[derive(Debug, Clone, PartialEq)]
pub struct XyzColumn {
    pub name: String,
    /// Components per atom.
    pub count: usize,
    pub values: XyzColumnValues,
}

/// One extxyz frame stored by column.
#[derive(Debug, Clone, PartialEq)]
pub struct XyzArrayFrame {
    pub elements: Vec<Element>,
    /// Cartesian coordinates, `natoms * 3` entries in row order.
    pub positions: Vec<f64>,
    pub columns: Vec<XyzColumn>,
    pub comment: String,
    pub lattice: Option<[f64; 9]>,
    pub info: Vec<(String, String)>,
}

fn empty_column((name, kind, count): &PropertyColumn, rows: usize) -> XyzColumn {
    let capacity = rows.saturating_mul((*count).min(16));
    let values = match kind {
        XyzPropertyKind::Real => XyzColumnValues::Real(Vec::with_capacity(capacity)),
        XyzPropertyKind::Integer => XyzColumnValues::Integer(Vec::with_capacity(capacity)),
        XyzPropertyKind::Logical => XyzColumnValues::Logical(Vec::with_capacity(capacity)),
        XyzPropertyKind::String => XyzColumnValues::Str(Vec::with_capacity(capacity)),
    };
    XyzColumn {
        name: name.clone(),
        count: *count,
        values,
    }
}

fn push_value(column: &mut XyzColumn, raw: &str, lineno: usize) -> Result<(), XyzError> {
    let invalid = || XyzError::InvalidPropertyValue {
        line: lineno,
        property: column.name.clone(),
        raw: raw.to_string(),
    };
    match &mut column.values {
        XyzColumnValues::Real(v) => v.push(parse_xyz_real(raw).map_err(|_| invalid())?),
        XyzColumnValues::Integer(v) => v.push(raw.parse().map_err(|_| invalid())?),
        XyzColumnValues::Logical(v) => v.push(match raw {
            "T" | "True" | "true" | "1" => true,
            "F" | "False" | "false" | "0" => false,
            _ => return Err(invalid()),
        }),
        XyzColumnValues::Str(v) => v.push(raw.to_string()),
    }
    Ok(())
}

fn parse_one_frame_arrays(text: &str) -> Result<(XyzArrayFrame, &str), XyzError> {
    let (declared, comment_line, mut rest) = parse_frame_head(text)?;
    let (lattice, header, info) = parse_extxyz_header(comment_line)?;

    // `declared` is untrusted: never reserve more rows than the text can hold.
    let capacity = declared.min(rest.len() / 8 + 1);
    let mut elements = Vec::with_capacity(capacity);
    let mut positions = Vec::with_capacity(capacity * 3);
    let mut columns: Vec<XyzColumn> = header[2..]
        .iter()
        .map(|column| empty_column(column, capacity))
        .collect();
    let expected: usize = header.iter().map(|(_, _, count)| count).sum();
    let mut tokens = Vec::new();

    for lineno in (3usize..).take(declared) {
        let Some((raw_line, next_rest)) = next_line(rest) else {
            break;
        };
        rest = next_rest;

        tokens.clear();
        tokens.extend(raw_line.split_whitespace());
        if tokens.len() != expected {
            return Err(XyzError::PropertyColumnMismatch {
                line: lineno,
                expected,
                found: tokens.len(),
            });
        }
        let element =
            element_from_xyz_symbol(tokens[0]).ok_or_else(|| XyzError::UnknownElement {
                symbol: tokens[0].to_string(),
                line: lineno,
            })?;
        elements.push(element);
        positions.push(parse_coordinate(tokens[1], "x", lineno)?);
        positions.push(parse_coordinate(tokens[2], "y", lineno)?);
        positions.push(parse_coordinate(tokens[3], "z", lineno)?);

        let mut values = tokens[4..].iter();
        for column in &mut columns {
            for raw in values.by_ref().take(column.count) {
                push_value(column, raw, lineno)?;
            }
        }
    }

    if elements.len() != declared {
        return Err(XyzError::AtomCountMismatch {
            declared,
            found: elements.len(),
        });
    }

    Ok((
        XyzArrayFrame {
            elements,
            positions,
            columns,
            comment: comment_line.to_string(),
            lattice,
            info,
        },
        rest,
    ))
}

/// Parse one frame of Extended XYZ by column. Trailing text is ignored. Use
/// this on the blocks of an [`ExtxyzBlockReader`], for example in parallel.
pub fn parse_extxyz_arrays(text: &str) -> Result<XyzArrayFrame, XyzError> {
    parse_one_frame_arrays(text).map(|(frame, _rest)| frame)
}

fn whole_block(text: &str) -> Result<(String, &str), XyzError> {
    Ok((text.to_owned(), ""))
}

/// Splits an Extended XYZ source into the unparsed text of each frame, under
/// the same resource limits as [`ExtxyzFileReader`].
pub struct ExtxyzBlockReader<R: std::io::BufRead> {
    frames: frame_stream::BufFrames<R>,
}

impl<R: std::io::BufRead> ExtxyzBlockReader<R> {
    pub fn new(reader: R) -> Self {
        Self {
            frames: frame_stream::BufFrames::new(reader, XyzParseLimits::default()),
        }
    }
}

impl<R: std::io::BufRead> Iterator for ExtxyzBlockReader<R> {
    type Item = Result<String, XyzError>;

    fn next(&mut self) -> Option<Self::Item> {
        self.frames.next_frame(whole_block)
    }
}

/// Streaming columnar Extended XYZ iterator, the counterpart of
/// [`ExtxyzFileReader`].
pub struct ExtxyzArrayReader<R: std::io::BufRead> {
    frames: frame_stream::BufFrames<R>,
}

impl<R: std::io::BufRead> ExtxyzArrayReader<R> {
    pub fn new(reader: R) -> Self {
        Self::with_limits(reader, XyzParseLimits::default())
    }

    pub fn with_limits(reader: R, limits: XyzParseLimits) -> Self {
        Self {
            frames: frame_stream::BufFrames::new(reader, limits),
        }
    }
}

impl<R: std::io::BufRead> Iterator for ExtxyzArrayReader<R> {
    type Item = Result<XyzArrayFrame, XyzError>;

    fn next(&mut self) -> Option<Self::Item> {
        self.frames.next_frame(parse_one_frame_arrays)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn read(text: &str) -> Vec<Result<XyzArrayFrame, XyzError>> {
        ExtxyzArrayReader::new(std::io::Cursor::new(text)).collect()
    }

    #[test]
    fn columns_match_the_row_wise_parser() {
        let text = "2\nLattice=\"5 0 0 0 5 0 0 0 5\" Properties=species:S:1:pos:R:3:forces:R:3:tag:I:1:fixed:L:1:name:S:1 energy=-1.5\nO 0 0 0 1 2 3 7 T a\nH 0.5 0 1 4 5 6 8 F b\n";
        let frames = read(text);
        let columnar = frames[0].as_ref().unwrap();
        let rows = parse_extxyz(text).unwrap();
        assert_eq!(columnar.positions, [0.0, 0.0, 0.0, 0.5, 0.0, 1.0]);
        assert_eq!(columnar.elements.len(), rows.atoms.len());
        assert_eq!(columnar.lattice, rows.lattice);
        assert_eq!(columnar.info, rows.info);
        assert_eq!(
            columnar.columns[0].values,
            XyzColumnValues::Real(vec![1.0, 2.0, 3.0, 4.0, 5.0, 6.0])
        );
        assert_eq!(
            columnar.columns[1].values,
            XyzColumnValues::Integer(vec![7, 8])
        );
        assert_eq!(
            columnar.columns[2].values,
            XyzColumnValues::Logical(vec![true, false])
        );
        assert_eq!(
            columnar.columns[3].values,
            XyzColumnValues::Str(vec!["a".into(), "b".into()])
        );
    }

    #[test]
    fn errors_match_the_row_wise_parser() {
        for text in [
            "1\nc\nXx 0 0 0\n",
            "1\nc\nC 0 0\n",
            "1\nc\nC nan 0 0\n",
            "2\nc\nC 0 0 0\n",
            "1\nProperties=species:S:1:pos:R:3:q:I:1\nC 0 0 0 x\n",
        ] {
            let row = ExtxyzFileReader::new(std::io::Cursor::new(text))
                .next()
                .unwrap()
                .unwrap_err();
            assert_eq!(read(text)[0].as_ref().unwrap_err(), &row, "{text}");
        }
    }

    #[test]
    fn blocks_parse_to_the_same_frames() {
        let text = "1\na=1\nC 0 0 0\n\n1\nb=2\nO 1 2 3";
        let blocks: Vec<_> = ExtxyzBlockReader::new(std::io::Cursor::new(text))
            .map(|block| parse_extxyz_arrays(&block.unwrap()))
            .collect();
        assert_eq!(blocks, read(text));
        assert_eq!(blocks.len(), 2);
    }

    #[test]
    fn huge_declared_count_does_not_reserve() {
        assert!(read("99999999999\nc\nC 0 0 0\n")[0].is_err());
    }
}
