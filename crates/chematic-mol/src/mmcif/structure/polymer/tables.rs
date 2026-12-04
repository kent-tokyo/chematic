use std::collections::{HashMap, HashSet};

use super::MmcifStructureError;
use crate::{ccd::tokens::Token, mmcif::split_tag};

pub(super) struct Table<'a> {
    headers: Vec<String>,
    values: Vec<Token<'a>>,
}

pub(super) struct Row<'a, 'b> {
    headers: &'b [String],
    values: &'b [Token<'a>],
    category: &'b str,
}

impl<'a> Row<'a, '_> {
    pub(super) fn index(&self, name: &str) -> Option<usize> {
        self.headers.iter().position(|field| field == name)
    }

    pub(super) fn get_at(&self, index: Option<usize>) -> Option<&'a str> {
        let token = self.values[index?];
        (!token.bare || !matches!(token.value, "." | "?")).then_some(token.value)
    }

    pub(super) fn get(&self, name: &str) -> Option<&'a str> {
        self.get_at(self.index(name))
    }

    pub(super) fn require(&self, name: &str) -> Result<&'a str, MmcifStructureError> {
        self.get(name).ok_or_else(|| invalid(self.category, name))
    }
}

pub(super) fn invalid(category: &str, description: &str) -> MmcifStructureError {
    MmcifStructureError::Syntax(format!("_{category}: invalid or missing {description}"))
}

impl<'a> Table<'a> {
    pub(super) fn headers(&self) -> &[String] {
        &self.headers
    }

    pub(super) fn rows<'b>(&'b self, category: &'b str) -> impl Iterator<Item = Row<'a, 'b>> {
        self.values
            .chunks_exact(self.headers.len())
            .map(move |values| Row {
                headers: &self.headers,
                values,
                category,
            })
    }
}

/// Exclude coordinate values after they have been consumed by the structure
/// reader. Retain the header and first value so surrounding items remain separated.
pub(super) fn without_atom_site_loop<'a>(tokens: &[Token<'a>]) -> Vec<Token<'a>> {
    let mut metadata = Vec::with_capacity(tokens.len().min(4096));
    let mut index = 0;
    while index < tokens.len() {
        if tokens[index].keyword("loop_") {
            let start = index + 1;
            let width = tokens[start..]
                .iter()
                .take_while(|token| token.tag())
                .count();
            let end = start
                + width
                + tokens[start + width..]
                    .iter()
                    .take_while(|token| !token.control())
                    .count();
            let is_atom_site = tokens
                .get(start)
                .and_then(|token| split_tag(token.value))
                .is_some_and(|(category, _)| category.eq_ignore_ascii_case("atom_site"));
            let retained_end = if is_atom_site {
                (start + width + 1).min(end)
            } else {
                end
            };
            metadata.extend_from_slice(&tokens[index..retained_end]);
            index = end;
        } else {
            metadata.push(tokens[index]);
            index += 1;
        }
    }
    metadata
}

pub(super) fn read<'a>(
    tokens: &[Token<'a>],
    wanted: &[&str],
) -> Result<HashMap<String, Table<'a>>, MmcifStructureError> {
    let mut reader = Reader {
        wanted,
        tables: HashMap::new(),
        loops: HashSet::new(),
    };
    let mut index = 0;
    while let Some(token) = tokens.get(index).copied() {
        index += 1;
        if token.keyword("loop_") {
            index += reader.read_loop(&tokens[index..])?;
        } else if token.tag()
            && let Some((category, field)) = split_tag(token.value)
        {
            if let Some(value) = tokens.get(index).filter(|value| !value.control()) {
                reader.read_item(category, field, *value)?;
                index += 1;
            } else if reader.wants(category) {
                return Err(invalid(category, field));
            }
        }
    }
    Ok(reader.tables)
}

struct Reader<'a, 'b> {
    wanted: &'b [&'b str],
    tables: HashMap<String, Table<'a>>,
    loops: HashSet<String>,
}

impl<'a> Reader<'a, '_> {
    fn wants(&self, category: &str) -> bool {
        self.wanted
            .iter()
            .any(|name| name.eq_ignore_ascii_case(category))
    }

    fn read_item(
        &mut self,
        category: &str,
        field: &str,
        value: Token<'a>,
    ) -> Result<(), MmcifStructureError> {
        if !self.wants(category) {
            return Ok(());
        }
        let category = category.to_ascii_lowercase();
        let table = self
            .tables
            .entry(category.clone())
            .or_insert_with(|| Table {
                headers: Vec::new(),
                values: Vec::new(),
            });
        let field = field.to_ascii_lowercase();
        if self.loops.contains(&category) || table.headers.contains(&field) {
            return Err(invalid(&category, "duplicate data item"));
        }
        table.headers.push(field);
        table.values.push(value);
        Ok(())
    }

    fn read_loop(&mut self, tokens: &[Token<'a>]) -> Result<usize, MmcifStructureError> {
        let width = tokens.iter().take_while(|token| token.tag()).count();
        let count = tokens[width..]
            .iter()
            .take_while(|token| !token.control())
            .count();
        let end = width + count;
        let Some((category, _)) = tokens.first().and_then(|token| split_tag(token.value)) else {
            return Ok(end);
        };
        if !self.wants(category) {
            return Ok(end);
        }
        let category = category.to_ascii_lowercase();
        let mut headers = Vec::with_capacity(width);
        for token in &tokens[..width] {
            let (name, field) =
                split_tag(token.value).ok_or_else(|| invalid(&category, "loop tag"))?;
            let field = field.to_ascii_lowercase();
            if !name.eq_ignore_ascii_case(&category) || headers.contains(&field) {
                return Err(invalid(&category, "mixed or duplicate loop tag"));
            }
            headers.push(field);
        }
        if width == 0
            || count == 0
            || !count.is_multiple_of(width)
            || self.tables.contains_key(&category)
        {
            return Err(invalid(&category, "loop rows"));
        }
        self.loops.insert(category.clone());
        self.tables.insert(
            category,
            Table {
                headers,
                values: tokens[width..end].to_vec(),
            },
        );
        Ok(end)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::CcdParseLimits;
    use crate::ccd::tokens::tokenize;

    #[test]
    fn filtering_atom_rows_preserves_missing_value_error() {
        let input = "_entity_poly.entity_id\nloop_\n_atom_site.id\n1\n_other.item value\n";
        let tokens = tokenize(input, &CcdParseLimits::default()).unwrap();
        let filtered = without_atom_site_loop(&tokens);
        let original_error = read(&tokens, &["entity_poly"]).err().unwrap();
        let filtered_error = read(&filtered, &["entity_poly"]).err().unwrap();
        assert_eq!(original_error.to_string(), filtered_error.to_string());
    }

    #[test]
    fn filtering_atom_rows_preserves_following_scalar_item() {
        let input = "loop_\n_atom_site.id\n1\n_entity_poly.entity_id 42\n";
        let tokens = tokenize(input, &CcdParseLimits::default()).unwrap();
        let filtered = without_atom_site_loop(&tokens);
        let original = read(&tokens, &["entity_poly"]).unwrap();
        let reduced = read(&filtered, &["entity_poly"]).unwrap();
        let entity = |tables: &HashMap<String, Table<'_>>| {
            tables["entity_poly"]
                .rows("entity_poly")
                .next()
                .unwrap()
                .get("entity_id")
                .unwrap()
                .to_owned()
        };
        assert_eq!(entity(&original), "42");
        assert_eq!(entity(&reduced), entity(&original));
    }
}
