//! Text extraction by file format. Image OCR needs `tesseract` and is not
//! covered here.

use std::io::Write as _;

use chemilva_mhlw::{extract_text, SdsError, SUPPORTED_EXTENSIONS};
use zip::write::SimpleFileOptions;

async fn text_of(name: &str, bytes: &[u8]) -> Result<String, SdsError> {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join(name);
    std::fs::write(&path, bytes).unwrap();
    extract_text(&path).await
}

fn archive(entries: &[(&str, &str)]) -> Vec<u8> {
    let mut zip = zip::ZipWriter::new(std::io::Cursor::new(Vec::new()));
    for (name, content) in entries {
        zip.start_file(*name, SimpleFileOptions::default()).unwrap();
        zip.write_all(content.as_bytes()).unwrap();
    }
    zip.finish().unwrap().into_inner()
}

#[tokio::test]
async fn delimited_text_becomes_tab_separated_rows() {
    let csv = "\u{feff}項目,値,\n\"製品名\",\"エタノール, 99%\",\n,,\n";
    assert_eq!(
        text_of("a.csv", csv.as_bytes()).await.unwrap(),
        "項目\t値\n製品名\tエタノール, 99%\n"
    );
    assert_eq!(
        text_of("a.tsv", b"CAS\t\"64-17-5\n").await.unwrap(),
        "CAS\t\"64-17-5\n"
    );
}

#[tokio::test]
async fn text_files_need_not_be_utf8() {
    let source = "安全データシート\n製品名：テスト用エタノール\n会社名：テスト化学株式会社\n";
    let (bytes, _, _) = encoding_rs::SHIFT_JIS.encode(source);
    for name in ["a.txt", "a.md"] {
        assert_eq!(text_of(name, &bytes).await.unwrap(), source, "{name}");
    }
    let html = format!("<html><body><p>{source}</p></body></html>");
    let (bytes, _, _) = encoding_rs::SHIFT_JIS.encode(&html);
    let text = text_of("a.html", &bytes).await.unwrap();
    assert!(text.contains("テスト化学株式会社"), "{text}");
}

#[tokio::test]
async fn rtf_and_macro_enabled_word() {
    assert_eq!(
        text_of("a.rtf", br"{\rtf1 one\par two}").await.unwrap(),
        "one\ntwo\n"
    );
    assert!(text_of("a.rtf", b"not rtf").await.is_err());
    let document = r#"<w:document xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main"><w:body><w:p><w:r><w:t>Product</w:t></w:r></w:p></w:body></w:document>"#;
    let docm = archive(&[("word/document.xml", document)]);
    assert_eq!(text_of("a.docm", &docm).await.unwrap(), "Product\n");
}

#[tokio::test]
async fn word_tables_breaks_links_and_insertions() {
    let document = r#"<w:document xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main"><w:body>
<w:tbl><w:tr><w:tc><w:p><w:r><w:t>CAS</w:t></w:r></w:p></w:tc><w:tc><w:p><w:r><w:t>64-17-5</w:t></w:r></w:p></w:tc></w:tr></w:tbl>
<w:p><w:hyperlink><w:r><w:t>first </w:t></w:r><w:r><w:t>second</w:t></w:r></w:hyperlink></w:p>
<w:p><w:r><w:t>a</w:t><w:tab/><w:t>b</w:t><w:br/><w:t>c</w:t></w:r></w:p>
<w:p><w:ins><w:r><w:t>added</w:t></w:r></w:ins><w:del><w:r><w:delText>removed</w:delText></w:r></w:del><w:fldSimple><w:r><w:t> field</w:t></w:r></w:fldSimple></w:p>
</w:body></w:document>"#;
    let docx = archive(&[("word/document.xml", document)]);
    assert_eq!(
        text_of("a.docx", &docx).await.unwrap(),
        "CAS\t64-17-5\nfirst second\na\tb\nc\nadded field\n"
    );
}

#[tokio::test]
async fn open_document_text() {
    let content = r#"<office:document-content xmlns:office="urn:oasis:names:tc:opendocument:xmlns:office:1.0" xmlns:text="urn:oasis:names:tc:opendocument:xmlns:text:1.0" xmlns:table="urn:oasis:names:tc:opendocument:xmlns:table:1.0"><office:body><office:text>
<text:tracked-changes><text:p>deleted</text:p></text:tracked-changes>
<text:h>Identification</text:h>
<text:p>Product<text:s text:c="2"/><text:span>name</text:span><text:line-break/>next</text:p>
<table:table><table:table-row><table:table-cell><text:p>CAS</text:p></table:table-cell><table:table-cell><text:p>64-17-5</text:p></table:table-cell></table:table-row></table:table>
</office:text></office:body></office:document-content>"#;
    assert_eq!(
        text_of("a.odt", &archive(&[("content.xml", content)]))
            .await
            .unwrap(),
        "Identification\nProduct  name\nnext\nCAS\t64-17-5\n"
    );
}

#[tokio::test]
async fn slides_follow_presentation_order() {
    let slide = |text: &str| {
        format!(
            r#"<p:sld xmlns:p="http://schemas.openxmlformats.org/presentationml/2006/main" xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main"><p:txBody><a:p><a:pPr/><a:r><a:t>{text}</a:t></a:r></a:p></p:txBody></p:sld>"#
        )
    };
    let presentation = r#"<p:presentation xmlns:p="http://schemas.openxmlformats.org/presentationml/2006/main" xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships"><p:sldIdLst><p:sldId id="256" r:id="rId2"/><p:sldId id="257" r:id="rId1"/></p:sldIdLst></p:presentation>"#;
    let rels = r#"<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships"><Relationship Id="rId1" Target="slides/slide1.xml"/><Relationship Id="rId2" Target="/ppt/slides/slide2.xml"/></Relationships>"#;
    let pptx = archive(&[
        ("ppt/presentation.xml", presentation),
        ("ppt/_rels/presentation.xml.rels", rels),
        ("ppt/slides/slide1.xml", &slide("second")),
        ("ppt/slides/slide2.xml", &slide("first")),
    ]);
    assert_eq!(text_of("a.pptx", &pptx).await.unwrap(), "first\nsecond\n");
}

#[tokio::test]
async fn every_listed_extension_is_recognized() {
    for extension in SUPPORTED_EXTENSIONS {
        let result = chemilva_mhlw::detect_format_str(&format!("a.{extension}"));
        assert!(result.is_ok(), "{extension}");
    }
    assert!(matches!(
        text_of("a.doc", b"x").await,
        Err(SdsError::UnsupportedFormat(_))
    ));
}
