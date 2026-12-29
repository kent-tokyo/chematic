//! Bounded, ordered XYZ and Extended XYZ trajectory readers.
use crate::Frame;
use chematic_core::Element;
use chematic_mol::{ExtxyzFileReader, XyzFileReader, XyzFrame, XyzParseLimits};
use std::io::BufRead;

/// The original frame is retained, including comments and Extended XYZ properties.
#[derive(Debug, Clone)]
pub struct XyzTrajectoryFrame {
    pub frame: Frame,
    pub source: XyzFrame,
}

#[derive(Debug)]
#[non_exhaustive]
pub enum XyzTrajectoryError {
    Parse(chematic_mol::XyzError),
    AtomOrderChanged,
    NonFiniteCell,
}

enum Reader<R: BufRead> {
    Xyz(XyzFileReader<R>),
    Extended(ExtxyzFileReader<R>),
}

/// Stops on the first parse error or change in the ordered element sequence.
/// Same-element atom swaps cannot be detected without external atom IDs.
pub struct XyzTrajectoryReader<R: BufRead> {
    reader: Reader<R>,
    elements: Option<Vec<Element>>,
    done: bool,
}

impl<R: BufRead> XyzTrajectoryReader<R> {
    pub fn new(reader: R, extended: bool, limits: XyzParseLimits) -> Self {
        let reader = if extended {
            Reader::Extended(ExtxyzFileReader::with_limits(reader, limits))
        } else {
            Reader::Xyz(XyzFileReader::with_limits(reader, limits))
        };
        Self {
            reader,
            elements: None,
            done: false,
        }
    }
}

impl<R: BufRead> Iterator for XyzTrajectoryReader<R> {
    type Item = Result<XyzTrajectoryFrame, XyzTrajectoryError>;
    fn next(&mut self) -> Option<Self::Item> {
        if self.done {
            return None;
        }
        let next = match &mut self.reader {
            Reader::Xyz(r) => r.next(),
            Reader::Extended(r) => r.next(),
        }?;
        let source = match next {
            Ok(frame) => frame,
            Err(e) => {
                self.done = true;
                return Some(Err(XyzTrajectoryError::Parse(e)));
            }
        };
        let elements: Vec<_> = source.atoms.iter().map(|atom| atom.element).collect();
        if self
            .elements
            .as_ref()
            .is_some_and(|previous| previous != &elements)
        {
            self.done = true;
            return Some(Err(XyzTrajectoryError::AtomOrderChanged));
        }
        if source
            .lattice
            .is_some_and(|cell| cell.iter().any(|x| !x.is_finite()))
        {
            self.done = true;
            return Some(Err(XyzTrajectoryError::NonFiniteCell));
        }
        self.elements = Some(elements);
        let cell = source
            .lattice
            .map(|v| [[v[0], v[1], v[2]], [v[3], v[4], v[5]], [v[6], v[7], v[8]]]);
        let positions = source.atoms.iter().map(|a| [a.x, a.y, a.z]).collect();
        Some(Ok(XyzTrajectoryFrame {
            frame: Frame {
                positions,
                velocities: None,
                forces: None,
                cell,
                time_ps: None,
                step: None,
            },
            source,
        }))
    }
}
