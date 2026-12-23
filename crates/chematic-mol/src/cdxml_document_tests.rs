
use super::*;

#[test]
fn preserves_pages_objects_and_unknown_attributes() {
    let input = "<CDXML customRoot=\"keep\">\n<page id=\"p2\" custom=\"x\">\n<n id=\"1\" Element=\"6\" customNode=\"y\"/>\n<arrow id=\"a1\" Head3=\"yes\"/>\n</page>\n</CDXML>\n";
    let doc = CdxmlDocument::parse(input).unwrap();
    assert_eq!(doc.pages.len(), 1);
    assert_eq!(doc.pages[0].id.as_deref(), Some("p2"));
    assert_eq!(doc.pages[0].children[1].tag, "arrow");
    assert_eq!(doc.pages[0].children[1].kind(), CdxmlObjectKind::Arrow);
    assert_eq!(
        doc.pages[0].children[1].attributes["Head3"],
        Value::String("yes".into())
    );
    assert!(doc.diagnostics().is_empty());
    assert_eq!(doc.to_json()["pages"][0]["children"][1]["kind"], "Arrow");
    assert_eq!(doc.write(), input);
}

#[test]
fn reports_unknown_presentation_objects_without_dropping_them() {
    let input = "<CDXML>\n<page id=\"p1\">\n<customGraphic id=\"g1\"/>\n</page>\n</CDXML>";
    let doc = CdxmlDocument::parse(input).unwrap();
    let diagnostics = doc.diagnostics();
    assert_eq!(diagnostics.len(), 1);
    assert_eq!(diagnostics[0].code, "unsupported_presentation_object");
    assert_eq!(diagnostics[0].page_index, 0);
    assert_eq!(diagnostics[0].object_index, 0);
    assert_eq!(diagnostics[0].tag, "customGraphic");
    assert_eq!(
        doc.pages[0].children[0].kind(),
        CdxmlObjectKind::Unsupported("customGraphic".into())
    );
    assert_eq!(
        doc.to_json()["pages"][0]["children"][0]["kind"],
        serde_json::json!({"Unsupported": "customGraphic"})
    );
    assert_eq!(doc.write(), input);
    assert_eq!(doc.to_json()["diagnostics"].as_array().unwrap().len(), 1);
}

#[test]
fn reads_typed_transform_and_z_order_without_guessing() {
    let input = "<CDXML>\n<page id=\"p1\">\n<graphic Matrix=\"1 0 0 1 12.5 -3\" ZOrder=\"7\"/>\n</page>\n</CDXML>";
    let doc = CdxmlDocument::parse(input).unwrap();
    let object = &doc.pages[0].children[0];
    assert_eq!(
        object.transform().unwrap().unwrap().matrix,
        [1.0, 0.0, 0.0, 1.0, 12.5, -3.0]
    );
    assert_eq!(object.z_order().unwrap(), Some(7));

    let malformed = CdxmlDocument::parse(
        "<CDXML>\n<page id=\"p1\">\n<graphic Matrix=\"1 0\"/>\n</page>\n</CDXML>",
    )
    .unwrap();
    assert!(matches!(
        malformed.pages[0].children[0].transform(),
        Err(CdxmlError::InvalidCoords(_))
    ));
}

#[test]
fn reads_typed_text_style_and_rejects_invalid_size() {
    let input = "<CDXML>\n<page id=\"p1\">\n<text Font=\"Helvetica\" Size=\"12.5\" Justification=\"center\"/>\n</page>\n</CDXML>";
    let doc = CdxmlDocument::parse(input).unwrap();
    assert_eq!(
        doc.pages[0].children[0].text_style().unwrap(),
        Some(CdxmlTextStyle {
            font: Some("Helvetica".into()),
            size: Some(12.5),
            alignment: Some("center".into()),
        })
    );

    let malformed = CdxmlDocument::parse(
        "<CDXML>\n<page id=\"p1\">\n<caption Size=\"NaN\"/>\n</page>\n</CDXML>",
    )
    .unwrap();
    assert!(matches!(
        malformed.pages[0].children[0].text_style(),
        Err(CdxmlError::InvalidCoords(_))
    ));
}

#[test]
fn reads_typed_page_bounding_box_and_rejects_invalid_shape() {
    let input = "<CDXML>\n<page id=\"p1\" BoundingBox=\"0 100 200 0\">\n</page>\n</CDXML>";
    let doc = CdxmlDocument::parse(input).unwrap();
    assert_eq!(
        doc.pages[0].bounding_box().unwrap(),
        Some([0.0, 100.0, 200.0, 0.0])
    );

    let malformed = CdxmlDocument::parse(
        "<CDXML>\n<page id=\"p1\" BoundingBox=\"0 100 NaN 0\">\n</page>\n</CDXML>",
    )
    .unwrap();
    assert!(matches!(
        malformed.pages[0].bounding_box(),
        Err(CdxmlError::InvalidCoords(_))
    ));
}

#[test]
fn rejects_missing_or_ambiguous_document_root() {
    for input in ["garbage", "<CDXMLFoo/>", "<CDXML>"] {
        assert!(matches!(
            CdxmlDocument::parse(input),
            Err(CdxmlError::InvalidDocument(_))
        ));
    }
}

#[test]
fn rejects_malformed_page_nesting() {
    for input in [
        "<CDXML>\n</page>\n</CDXML>",
        "<CDXML>\n<page id=\"p1\">\n<page id=\"p2\">\n</page>\n</page>\n</CDXML>",
    ] {
        assert!(matches!(
            CdxmlDocument::parse(input),
            Err(CdxmlError::InvalidDocument(_))
        ));
    }
}

#[test]
fn accepts_empty_document_with_exact_root_name() {
    let doc = CdxmlDocument::parse("<CDXML></CDXML>").unwrap();
    assert_eq!(doc.page_count(), 0);
}

#[test]
fn accepts_self_closing_empty_page() {
    let doc = CdxmlDocument::parse("<CDXML><page id=\"empty\"/></CDXML>").unwrap();
    assert_eq!(doc.page_ids(), vec![Some("empty")]);
    assert!(doc.pages[0].children.is_empty());
}

#[test]
fn extracts_pages_from_minified_cdxml_without_changing_source() {
    let input = "<CDXML><page id=\"p1\"><arrow id=\"a1\"/></page></CDXML>";
    let doc = CdxmlDocument::parse(input).unwrap();
    assert_eq!(doc.page_count(), 1);
    assert_eq!(doc.page_ids(), vec![Some("p1")]);
    assert_eq!(doc.pages[0].children[0].tag, "arrow");
    assert_eq!(doc.write(), input);
}

#[test]
fn edits_minified_cdxml_without_expanding_its_layout() {
    let input = "<CDXML><page id=\"p1\"><arrow id=\"a1\"/></page></CDXML>";
    let doc = CdxmlDocument::parse(input).unwrap();
    let edited = doc
        .apply(&CdxmlEdit::SetPageAttribute {
            page_id: "p1".into(),
            key: "title".into(),
            value: "Page 1".into(),
        })
        .unwrap();
    assert!(!edited.write().contains('\n'));
    assert!(edited.write().contains("title=\"Page 1\""));
    assert_eq!(edited.page_count(), 1);
}

#[test]
fn rejects_page_budget() {
    let input = "<CDXML>\n<page id=\"p1\"></page>\n</CDXML>";
    let limits = CdxmlParseLimits {
        max_fragments: 0,
        ..Default::default()
    };
    assert!(matches!(
        CdxmlDocument::parse_with_limits(input, &limits),
        Err(CdxmlError::ResourceLimit {
            resource: "pages",
            ..
        })
    ));
}

#[test]
fn rejects_attribute_budget() {
    let input = "<CDXML root_attr=\"1234567890\">\n<page id=\"p1\" page_attr=\"1234567890\">\n<arrow id=\"a1\" object_attr=\"1234567890\"/>\n</page>\n</CDXML>";
    let limits = CdxmlParseLimits {
        max_attribute_bytes: 8,
        ..Default::default()
    };
    assert!(matches!(
        CdxmlDocument::parse_with_limits(input, &limits),
        Err(CdxmlError::ResourceLimit {
            resource: "attributes",
            ..
        })
    ));
}

#[test]
fn applies_page_and_object_edits_without_losing_unknown_data() {
    let input = "<CDXML>\n<page id=\"p1\" keep=\"yes\">\n<arrow id=\"a1\" custom=\"z\"/>\n</page>\n</CDXML>";
    let doc = CdxmlDocument::parse(input).unwrap();
    let doc = doc
        .apply(&CdxmlEdit::SetPageAttribute {
            page_id: "p1".into(),
            key: "title".into(),
            value: "Page 1".into(),
        })
        .unwrap();
    let doc = doc
        .apply(&CdxmlEdit::ReplaceObject {
            page_id: "p1".into(),
            object_index: 0,
            raw_xml: "<text id=\"t1\" custom=\"z\"/>".into(),
        })
        .unwrap();
    let doc = doc
        .apply(&CdxmlEdit::SetObjectAttribute {
            page_id: "p1".into(),
            object_index: 0,
            key: "label".into(),
            value: "A&B".into(),
        })
        .unwrap();
    assert!(doc.write().contains("title=\"Page 1\""));
    assert!(doc.write().contains("<text"));
    assert!(doc.write().contains("custom=\"z\""));
    assert!(doc.write().contains("label=\"A&amp;B\""));

    let doc = doc
        .apply(&CdxmlEdit::InsertObject {
            page_id: "p1".into(),
            object_index: 1,
            raw_xml: "<graphic id=\"g1\"/>".into(),
        })
        .unwrap();
    assert!(doc.write().contains("<graphic id=\"g1\"/>"));
    let doc = doc
        .apply(&CdxmlEdit::RemoveObject {
            page_id: "p1".into(),
            object_index: 1,
        })
        .unwrap();
    assert!(!doc.write().contains("<graphic id=\"g1\"/>"));
}

#[test]
fn rejects_non_element_object_edits() {
    let input = "<CDXML>\n<page id=\"p1\">\n<arrow id=\"a1\"/>\n</page>\n</CDXML>";
    let doc = CdxmlDocument::parse(input).unwrap();
    let error = doc
        .apply(&CdxmlEdit::ReplaceObject {
            page_id: "p1".into(),
            object_index: 0,
            raw_xml: "not xml".into(),
        })
        .unwrap_err();
    assert!(matches!(error, CdxmlError::InvalidCoords(_)));
}

#[test]
fn rejects_invalid_attribute_names_in_edits() {
    let input = "<CDXML>\n<page id=\"p1\">\n<arrow id=\"a1\"/>\n</page>\n</CDXML>";
    let doc = CdxmlDocument::parse(input).unwrap();
    let error = doc
        .apply(&CdxmlEdit::SetObjectAttribute {
            page_id: "p1".into(),
            object_index: 0,
            key: "bad\" key".into(),
            value: "value".into(),
        })
        .unwrap_err();
    assert!(matches!(error, CdxmlError::InvalidCoords(_)));
}

#[test]
fn edits_preserve_line_ending_and_trailing_newline_style() {
    let input = "<CDXML>\r\n<page id=\"p1\">\r\n<arrow id=\"a1\"/>\r\n</page>\r\n</CDXML>";
    let doc = CdxmlDocument::parse(input).unwrap();
    let edited = doc
        .apply(&CdxmlEdit::SetPageAttribute {
            page_id: "p1".into(),
            key: "title".into(),
            value: "Page 1".into(),
        })
        .unwrap();
    assert!(edited.write().contains("\r\n"));
    assert!(!edited.write().replace("\r\n", "").contains('\n'));
    assert!(!edited.write().ends_with('\n'));
}

#[test]
fn edits_reuse_the_document_resource_limits() {
    let input = "<CDXML>\n<page id=\"p1\">\n<arrow id=\"a1\"/>\n</page>\n</CDXML>";
    let limits = CdxmlParseLimits {
        max_attribute_bytes: 12,
        ..Default::default()
    };
    let doc = CdxmlDocument::parse_with_limits(input, &limits).unwrap();
    let error = doc
        .apply(&CdxmlEdit::SetObjectAttribute {
            page_id: "p1".into(),
            object_index: 0,
            key: "label".into(),
            value: "this value exceeds the original limit".into(),
        })
        .unwrap_err();
    assert!(matches!(
        error,
        CdxmlError::ResourceLimit {
            resource: "attributes",
            ..
        }
    ));
}

#[test]
fn edits_reject_ambiguous_page_ids() {
    let input = "<CDXML>\n<page id=\"p1\">\n<arrow id=\"a1\"/>\n</page>\n<page id=\"p1\">\n<arrow id=\"a2\"/>\n</page>\n</CDXML>";
    let doc = CdxmlDocument::parse(input).unwrap();
    let error = doc
        .apply(&CdxmlEdit::SetPageAttribute {
            page_id: "p1".into(),
            key: "title".into(),
            value: "ambiguous".into(),
        })
        .unwrap_err();
    assert!(matches!(error, CdxmlError::AmbiguousPageId(ref id) if id == "p1"));
}

#[test]
fn replaces_nested_object_by_loss_preserving_path() {
    let input = "<CDXML>\n<page id=\"p1\">\n<group id=\"g1\" unknown=\"keep\">\n<arrow id=\"a1\" Custom=\"keep\"/>\n</group>\n</page>\n</CDXML>";
    let doc = CdxmlDocument::parse(input).unwrap();
    assert_eq!(doc.pages[0].children[0].path, vec![0]);
    assert_eq!(doc.pages[0].children[1].path, vec![0, 0]);
    assert_eq!(doc.pages[0].child_objects(&[]).len(), 1);
    assert_eq!(doc.pages[0].child_objects(&[0])[0].tag, "arrow");
    assert_eq!(doc.pages[0].object_at_path(&[0, 0]).unwrap().tag, "arrow");
    let doc = doc
        .apply(&CdxmlEdit::ReplaceObjectPath {
            page_id: "p1".into(),
            path: vec![0, 0],
            raw_xml: "<text id=\"t1\" Custom=\"keep\"/>".into(),
        })
        .unwrap();
    let output = doc.write();
    assert!(output.contains("<group id=\"g1\" unknown=\"keep\">"));
    assert!(output.contains("<text id=\"t1\" Custom=\"keep\"/>"));
    assert!(!output.contains("<arrow id=\"a1\""));
}

#[test]
fn applies_json_command_across_multiple_pages() {
    let input = "<CDXML>\n<page id=\"p1\">\n<arrow id=\"a1\"/>\n</page>\n<page id=\"p2\">\n<text id=\"t1\"/>\n</page>\n</CDXML>";
    let doc = CdxmlDocument::parse(input).unwrap();
    assert_eq!(doc.page_count(), 2);
    assert_eq!(doc.page_ids(), vec![Some("p1"), Some("p2")]);
    let edited = doc
        .apply_json_edit(
            r#"{"kind":"set_page_attribute","page_id":"p2","key":"title","value":"Page 2"}"#,
        )
        .unwrap();
    assert!(
        edited.write().contains("title=\"Page 2\""),
        "{}",
        edited.write()
    );
    assert!(edited.write().contains("<arrow id=\"a1\"/>"));
}
