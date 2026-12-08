//! Header, budget and end-of-input refusals of the HISTORY stream reader.
use chematic_mol::DlpolyHistoryLimits;
use chematic_trajectory::dlpoly_stream::{HistoryStream, HistoryStreamError};
use std::io::{BufReader, Cursor};

fn open(
    text: &str,
    total: u64,
) -> Result<HistoryStream<BufReader<Cursor<Vec<u8>>>>, HistoryStreamError> {
    open_with(text, total, DlpolyHistoryLimits::default())
}

fn open_with(
    text: &str,
    total: u64,
    limits: DlpolyHistoryLimits,
) -> Result<HistoryStream<BufReader<Cursor<Vec<u8>>>>, HistoryStreamError> {
    HistoryStream::new(
        BufReader::new(Cursor::new(text.as_bytes().to_vec())),
        limits,
        total,
        1.,
        1.,
    )
}

const FRAME: &str = "timestep         1         1         0         0    0.001000\n\
O                1    1.000000    0.000000\n\
0.0 0.0 0.0\n";

#[test]
fn units_and_header_refusals() {
    let ok = "title\n0 0 1\n";
    assert!(matches!(
        HistoryStream::new(
            BufReader::new(Cursor::new(ok.as_bytes())),
            DlpolyHistoryLimits::default(),
            99,
            0.,
            1.
        ),
        Err(HistoryStreamError::Convert(_))
    ));
    let long_title = format!("{}\n0 0 1\n", "t".repeat(81));
    assert!(matches!(
        open(&long_title, 4096),
        Err(HistoryStreamError::InvalidHeader)
    ));
    assert!(matches!(
        open("title\nx 0 1\n", 4096),
        Err(HistoryStreamError::InvalidHeader)
    ));
    assert!(matches!(
        open("title\n0 x 1\n", 4096),
        Err(HistoryStreamError::InvalidHeader)
    ));
    assert!(matches!(
        open("title\n0 0 x\n", 4096),
        Err(HistoryStreamError::InvalidHeader)
    ));
    assert!(matches!(
        open("title\n3 0 1\n", 4096),
        Err(HistoryStreamError::InvalidHeader)
    ));
    // Fixed-width header without spaces between fields.
    let fixed = "title\n         0         0         1\n";
    assert!(open(fixed, 4096).is_ok());
    assert!(matches!(
        open("title\n0 0\n", 4096),
        Err(HistoryStreamError::InvalidHeader)
    ));
    let wide = "title\n         0         0         1 extra\n";
    assert!(matches!(
        open(wide, 4096),
        Err(HistoryStreamError::InvalidHeader)
    ));
    let limits = DlpolyHistoryLimits {
        max_input_bytes: 4,
        ..DlpolyHistoryLimits::default()
    };
    assert!(matches!(
        open_with(ok, 4096, limits),
        Err(HistoryStreamError::Limit)
    ));
    assert!(matches!(
        open("title\n", 4096),
        Err(HistoryStreamError::Truncated)
    ));
}

#[test]
fn byte_budget_refusals() {
    // Budget exhausted exactly at the end of the header.
    let text = format!("title\n0 0 1\n{FRAME}");
    let mut stream = open(&text, 12).unwrap();
    assert!(matches!(
        stream.next().unwrap(),
        Err(HistoryStreamError::Limit)
    ));
    assert!(stream.next().is_none());
    // Budget ends inside a line.
    assert!(matches!(open(&text, 8), Err(HistoryStreamError::Limit)));
    // Non-ASCII bytes.
    assert!(matches!(
        open("tïtle\n0 0 1\n", 4096),
        Err(HistoryStreamError::Limit)
    ));
    // A line longer than 4096 bytes.
    let long = format!("title\n0 0 1\n{}\n", "x".repeat(5000));
    let mut stream = open(&long, 1 << 20).unwrap();
    assert!(matches!(
        stream.next().unwrap(),
        Err(HistoryStreamError::Limit)
    ));
    let limits = DlpolyHistoryLimits {
        max_frames: 0,
        ..DlpolyHistoryLimits::default()
    };
    let mut stream = open_with(&text, 4096, limits).unwrap();
    assert!(matches!(
        stream.next().unwrap(),
        Err(HistoryStreamError::Limit)
    ));
}

#[test]
fn empty_and_blank_sources_report_no_frames() {
    let mut stream = open("title\n0 0 1\n", 4096).unwrap();
    assert!(matches!(
        stream.next().unwrap(),
        Err(HistoryStreamError::NoFrames)
    ));
    let mut stream = open("title\n0 0 1\n\n  \n", 4096).unwrap();
    assert!(matches!(
        stream.next().unwrap(),
        Err(HistoryStreamError::NoFrames)
    ));
    let mut stream = open("title\n0 0 1\n\nO\n", 4096).unwrap();
    assert!(matches!(
        stream.next().unwrap(),
        Err(HistoryStreamError::BlankRecord)
    ));
}

#[test]
fn fixed_width_header_without_separating_spaces() {
    let header = "title\n000000000100000000000000000001\n";
    assert!(open(header, 4096).is_ok());
}
