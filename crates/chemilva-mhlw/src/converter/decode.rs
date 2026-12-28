//! Text files that are not necessarily UTF-8.
//!
//! SDS text and CSV files from Japanese, Chinese and Korean suppliers are often
//! in a legacy encoding. Valid UTF-8 is always returned unchanged.

use encoding_rs::{Encoding, ISO_2022_JP};

pub(crate) fn decode_text(bytes: &[u8]) -> String {
    if let Some((encoding, bom_len)) = Encoding::for_bom(bytes) {
        if encoding != encoding_rs::UTF_8 {
            return encoding
                .decode_without_bom_handling(&bytes[bom_len..])
                .0
                .into_owned();
        }
    }
    // ISO-2022-JP is 7-bit, so it would pass the UTF-8 check below.
    if bytes.windows(3).any(|w| w == b"\x1b$B" || w == b"\x1b$@") {
        return ISO_2022_JP.decode(bytes).0.into_owned();
    }
    match std::str::from_utf8(bytes) {
        Ok(text) => text.to_string(),
        Err(_) => {
            let mut detector =
                chardetng::EncodingDetector::new(chardetng::Iso2022JpDetection::Deny);
            detector.feed(bytes, true);
            let encoding = detector.guess(None, chardetng::Utf8Detection::Deny);
            encoding.decode(bytes).0.into_owned()
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const JAPANESE: &str =
        "安全データシート\n製品名：テスト用エタノール\n会社名：テスト化学株式会社\n危険有害性の要約\n引火性の高い液体及び蒸気\n";

    fn round_trip(encoding: &'static Encoding, text: &str) {
        let (bytes, _, unmappable) = encoding.encode(text);
        assert!(!unmappable, "{}", encoding.name());
        assert_eq!(decode_text(&bytes), text, "{}", encoding.name());
    }

    #[test]
    fn legacy_encodings_are_detected() {
        round_trip(encoding_rs::SHIFT_JIS, JAPANESE);
        round_trip(encoding_rs::EUC_JP, JAPANESE);
        round_trip(ISO_2022_JP, JAPANESE);
        round_trip(
            encoding_rs::GBK,
            "化学品安全技术说明书\n产品名称：乙醇\n危险性概述：高度易燃液体和蒸气。\n企业名称：测试化学有限公司\n",
        );
        round_trip(
            encoding_rs::EUC_KR,
            "물질안전보건자료\n제품명: 에탄올\n유해성 위험성: 고인화성 액체 및 증기\n",
        );
    }

    #[test]
    fn utf8_is_unchanged_and_utf16_needs_a_bom() {
        assert_eq!(decode_text("\u{feff}a製品".as_bytes()), "\u{feff}a製品");
        let utf16: Vec<u8> = std::iter::once(0xfeff_u16)
            .chain(JAPANESE.encode_utf16())
            .flat_map(u16::to_le_bytes)
            .collect();
        assert_eq!(decode_text(&utf16), JAPANESE);
    }
}
