//! Script-based language tagging for synonyms.
//!
//! PubChem synonyms carry no language tag, so the language is inferred from
//! the writing system. This is exact for Hangul (Korean) and kana (Japanese),
//! but a name written only in Han characters (e.g. `酢酸`) is valid Japanese
//! *and* Chinese and cannot be split by script alone: such names are tagged
//! [`Script::Han`] and returned for both `ja` and `zh`.

/// Writing system of a synonym.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Script {
    /// Only Latin letters, digits and punctuation.
    Latin,
    /// Contains hiragana or katakana (Japanese).
    Kana,
    /// Contains Hangul (Korean).
    Hangul,
    /// Han characters without kana or Hangul (Japanese or Chinese).
    Han,
    /// Anything else (Cyrillic, Greek-only, Arabic, ...).
    Other,
}

/// A language the resolver can filter synonyms by.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Lang {
    /// English (Latin script).
    En,
    /// Japanese (kana, or Han-only).
    Ja,
    /// Chinese (Han-only).
    Zh,
    /// Korean (Hangul).
    Ko,
}

impl Lang {
    /// Parse `"en"`, `"ja"`, `"zh"` or `"ko"` (also `zh-hans`, `zh-cn`, ...).
    pub fn parse(code: &str) -> Option<Lang> {
        let c = code.trim().to_ascii_lowercase();
        match c.split(['-', '_']).next().unwrap_or("") {
            "en" => Some(Lang::En),
            "ja" | "jp" => Some(Lang::Ja),
            "zh" => Some(Lang::Zh),
            "ko" | "kr" => Some(Lang::Ko),
            _ => None,
        }
    }

    /// Whether a name written in `script` counts as this language.
    pub fn accepts(self, script: Script) -> bool {
        matches!(
            (self, script),
            (Lang::En, Script::Latin)
                | (Lang::Ja, Script::Kana | Script::Han)
                | (Lang::Zh, Script::Han)
                | (Lang::Ko, Script::Hangul)
        )
    }
}

/// Classify the writing system of a name.
pub fn script_of(name: &str) -> Script {
    let (mut kana, mut hangul, mut han, mut latin, mut other) = (false, false, false, false, false);
    for c in name.chars() {
        match c as u32 {
            0x3040..=0x30FF | 0x31F0..=0x31FF | 0xFF66..=0xFF9F => kana = true,
            0x1100..=0x11FF | 0x3130..=0x318F | 0xAC00..=0xD7AF => hangul = true,
            0x3400..=0x4DBF | 0x4E00..=0x9FFF | 0xF900..=0xFAFF | 0x20000..=0x2FA1F => han = true,
            _ if c.is_ascii_alphabetic() => latin = true,
            _ if c.is_alphabetic() && !is_greek_letter(c) => other = true,
            _ => {}
        }
    }
    if hangul {
        Script::Hangul
    } else if kana {
        Script::Kana
    } else if han {
        Script::Han
    } else if other {
        Script::Other
    } else if latin {
        Script::Latin
    } else {
        Script::Other
    }
}

/// Greek letters appear in English chemical names (`α-pinene`).
fn is_greek_letter(c: char) -> bool {
    matches!(c as u32, 0x0370..=0x03FF)
}

/// Keep the names written in a script that `lang` accepts, in input order.
pub fn filter_by_lang(names: &[String], lang: Lang) -> Vec<&str> {
    names
        .iter()
        .filter(|n| lang.accepts(script_of(n)))
        .map(String::as_str)
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn scripts() {
        assert_eq!(script_of("aspirin"), Script::Latin);
        assert_eq!(script_of("α-pinene"), Script::Latin);
        assert_eq!(script_of("2-acetoxybenzoic acid"), Script::Latin);
        assert_eq!(script_of("アスピリン"), Script::Kana);
        assert_eq!(script_of("アセチルサリチル酸"), Script::Kana);
        assert_eq!(script_of("乙酰水杨酸"), Script::Han);
        assert_eq!(script_of("酢酸"), Script::Han);
        assert_eq!(script_of("아스피린"), Script::Hangul);
        assert_eq!(script_of("аспирин"), Script::Other);
        assert_eq!(script_of("123"), Script::Other);
    }

    #[test]
    fn lang_filter() {
        let names: Vec<String> = ["aspirin", "アスピリン", "乙酰水杨酸", "아스피린", "аспирин"]
            .iter()
            .map(|s| s.to_string())
            .collect();
        assert_eq!(filter_by_lang(&names, Lang::En), vec!["aspirin"]);
        assert_eq!(
            filter_by_lang(&names, Lang::Ja),
            vec!["アスピリン", "乙酰水杨酸"]
        );
        assert_eq!(filter_by_lang(&names, Lang::Zh), vec!["乙酰水杨酸"]);
        assert_eq!(filter_by_lang(&names, Lang::Ko), vec!["아스피린"]);
        assert_eq!(Lang::parse("zh-Hans"), Some(Lang::Zh));
        assert_eq!(Lang::parse("KO"), Some(Lang::Ko));
        assert_eq!(Lang::parse("fr"), None);
    }
}
