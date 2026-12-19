//! SMILES rows packed into one text buffer.
//!
//! A `Vec<String>` spends a 24-byte header and a separate heap block on every
//! row; for a multi-million-row index that overhead is larger than the text
//! itself. Rows here share one buffer and are found through end offsets.
use serde::de::{Deserialize, Deserializer, SeqAccess, Visitor};
use serde::ser::{Serialize, Serializer};

#[derive(Default)]
pub(super) struct CompactStrings {
    text: String,
    ends: Vec<usize>,
}

impl CompactStrings {
    pub(super) fn try_push(&mut self, row: &str) -> Result<(), String> {
        self.text
            .try_reserve(row.len())
            .map_err(|_| "cannot allocate SMILES text".to_string())?;
        self.ends
            .try_reserve(1)
            .map_err(|_| "cannot allocate SMILES offsets".to_string())?;
        self.push(row);
        Ok(())
    }
    pub(super) fn push(&mut self, row: &str) {
        self.text.push_str(row);
        self.ends.push(self.text.len());
    }

    pub(super) fn len(&self) -> usize {
        self.ends.len()
    }

    pub(super) fn get(&self, index: usize) -> Option<&str> {
        let end = *self.ends.get(index)?;
        let start = index.checked_sub(1).map_or(0, |prev| self.ends[prev]);
        Some(&self.text[start..end])
    }

    pub(super) fn iter(&self) -> impl Iterator<Item = &str> {
        (0..self.len()).filter_map(|index| self.get(index))
    }

    pub(super) fn shrink_to_fit(&mut self) {
        self.text.shrink_to_fit();
        self.ends.shrink_to_fit();
    }
}

/// Serialized as a plain sequence of strings, the same JSON as `Vec<String>`.
impl Serialize for CompactStrings {
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        serializer.collect_seq(self.iter())
    }
}

impl<'de> Deserialize<'de> for CompactStrings {
    fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        struct Rows;
        impl<'de> Visitor<'de> for Rows {
            type Value = CompactStrings;
            fn expecting(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
                f.write_str("a sequence of strings")
            }
            fn visit_seq<A: SeqAccess<'de>>(self, mut seq: A) -> Result<Self::Value, A::Error> {
                let mut rows = CompactStrings::default();
                while let Some(row) = seq.next_element::<std::borrow::Cow<'de, str>>()? {
                    rows.push(&row);
                }
                rows.shrink_to_fit();
                Ok(rows)
            }
        }
        deserializer.deserialize_seq(Rows)
    }
}

#[cfg(test)]
mod tests {
    use super::CompactStrings;

    #[test]
    fn rows_round_trip_as_a_string_sequence() {
        let rows = ["CCO", "", "c1ccccc1", "C\"N\\O"];
        let mut compact = CompactStrings::default();
        for row in rows {
            compact.push(row);
        }
        assert_eq!(compact.len(), 4);
        assert_eq!(compact.iter().collect::<Vec<_>>(), rows);
        assert_eq!(compact.get(4), None);
        let json = serde_json::to_string(&compact).unwrap();
        assert_eq!(json, serde_json::to_string(&rows).unwrap());
        let back: CompactStrings = serde_json::from_str(&json).unwrap();
        assert_eq!(back.iter().collect::<Vec<_>>(), rows);
    }
}
