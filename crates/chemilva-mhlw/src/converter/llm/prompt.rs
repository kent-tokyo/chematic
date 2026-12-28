//! Fixed text of the system prompt.

pub(super) const MHLW_SCHEMA_HINT: &str = r#"Output a JSON object. CRITICAL: Use EXACTLY these key names — they must match the MHLW schema precisely.
{
  "Datasheet": { "IssueDate": "YYYY-MM-DD", "SDS-SchemaVersionNo": "1.0" },
  "Identification": {
    "TradeProductIdentity": { "TradeNameJP": "...", "TradeNameEN": "...", "ProductNoUser": ["ABC-123"] },
    "SupplierInformation": {
      "CompanyName": "...", "Department": "...", "PostCode": "...", "Address": "...",
      "Phone": "...", "Fax": "...", "Email": "...", "WorkingHours": "...",
      "EmergencyContact": [{ "Phone": "緊急連絡先番号", "WorkingHours": "24時間対応" }]
    },
    "UseAndUseAdvisedAgainst": {
      "Use": ["シランカップリング剤"],
      "UseAdvisedAgainst": ["特になし"]
    }
  },
  "HazardIdentification": {
    "Classification": {
      "PhysicochemicalEffect": { "FlammableLiquids": "区分2", "Explosives": "該当区分なし" },
      "HealthEffect": {
        "AcuteToxicityOral": "区分5",
        "AcuteToxicityDermal": "区分外",
        "SkinCorrosionIrritation": "区分2",
        "EyeDamageOrIrritation": "区分1",
        "RespiratorySensitisation": "該当区分なし",
        "SkinSensitisation": "該当区分なし",
        "GermCellMutagenicity": "分類対象外",
        "Carcinogenicity": "分類できない",
        "ReproductiveToxicity": { "Category": "区分2", "Lactation": "分類対象外" },
        "SpecificTargetOrganSE": [{ "Category": "区分3", "TargetOrgan": ["眼", "皮膚", "気道"], "AdditionalInfo": { "FullText": ["分類根拠の詳細テキスト"] } }],
        "SpecificTargetOrganRE": [{ "Category": "区分2", "TargetOrgan": ["腎臓"], "AdditionalInfo": { "FullText": ["分類根拠の詳細テキスト"] } }],
        "AspirationHazard": "該当区分なし"
      },
      "EnvironmentalEffect": { "AquaticToxicityAcute": "該当区分なし" }
    },
    "HazardLabelling": {
      "SignalWord": "危険",
      "HazardStatement": [{ "HazardStatementCode": "H225", "FullText": "引火性の高い液体および蒸気" }],
      "PrecautionaryStatements": {
        "Prevention": [{ "PrecautionaryStatementCode": "P210", "FullText": "熱から遠ざけること。" }],
        "Response": [{ "PrecautionaryStatementCode": "P370+P378", "FullText": "火災の場合：消火に適切な手段を用いること。" }],
        "Storage": [{ "PrecautionaryStatementCode": "P403+P235", "FullText": "換気の良い場所で保管すること。涼しい場所に置くこと。" }],
        "Disposal": [{ "PrecautionaryStatementCode": "P501", "FullText": "内容物・容器を法規に従って廃棄すること。" }]
      }
    }
  },
  "Composition": {
    "CompositionType": "単一物質",
    "CompositionAndConcentration": [{
      "SubstanceIdentifiers": {
        "SubstanceNames": { "IupacName": "エタノール", "GenericName": "エチルアルコール" },
        "SubstanceIdentity": { "CASno": { "FullText": ["64-17-5"] } }
      },
      "MolecularFormula": "C2H5OH",
      "MolecularWeight": 46.07,
      "Concentration": { "NumericRangeWithUnitAndQualifier": { "ExactValue": { "Value": 99.5 }, "Unit": "%" } }
    }]
  },
  "FirstAidMeasures": {
    "ExposureRoute": {
      "FirstAidInhalation": { "FullText": "新鮮な空気の場所に移動させ安静を保つ。" },
      "FirstAidSkin": { "FullText": "石鹸と水で洗い流す。" },
      "FirstAidEye": { "FullText": "水で十分に洗い流す。" },
      "FirstAidIngestion": { "FullText": "口をすすぐ。多量に飲み込んだ場合は医師に連絡する。" }
    }
  },
  "FireFightingMeasures": {
    "MediaToBeUsed": { "FullText": "粉末消火剤、二酸化炭素、泡、水噴霧" },
    "FireAndExplosionHazards": { "FullText": "..." },
    "FireFightingProcedures": { "FullText": "..." },
    "SpecialProtectiveEquipmentForFirefighters": { "FullText": "..." }
  },
  "AccidentalReleaseMeasures": {
    "HumanExposureAndEmergencyMeasuress": { "FullText": "..." },
    "EnvironmentalPrecautions": { "FullText": "..." },
    "ContainmentAndCleaningUp": { "FullText": "..." }
  },
  "HandlingAndStorage": {
    "SafeHandling": {
      "HandlingPrecautions": "火気厳禁。換気の良い場所で取り扱う。",
      "TechnicalMeasuresAndStorageConditions": {
        "ProtectiveMeasures": "適切な保護措置を講じる。",
        "VentilationCondition": "局所排気換気を確保する。"
      }
    },
    "Storage": {
      "ConditionsForSafeStorage": { "TechnicalMeasuresAndStorageConditions": "冷暗所に保管する。容器を密閉する。" }
    }
  },
  "ExposureControlPersonalProtection": {
    "OccupationalExposureLimits": [{ "AdditionalInfo": { "FullText": ["管理濃度：500 ppm (エタノール)；ACGIH TLV-TWA：1000 ppm"] } }],
    "AppropriateEngineeringControls": ["局所排気装置を設置する。"],
    "PersonalProtectionEquipment": {
      "EyeProtection": [{ "FullText": "保護眼鏡を着用する。" }],
      "SkinProtection": [{ "FullText": "保護手袋を着用する。" }],
      "RespiratoryProtection": [{ "FullText": "蒸気が高濃度の場合は有機ガス用防毒マスクを着用する。" }],
      "HandProtection": [{ "FullText": "保護手袋を着用する。" }]
    }
  },
  "PhysicalChemicalProperties": {
    "BasePhysicalChemicalProperties": { "PhysicalState": "液体", "Colour": "無色", "Odour": "特異臭" },
    "MeltingPointRelated": [{ "ItemName": "融点", "NumericRangeWithUnitAndQualifier": { "ExactValue": { "Value": -117.0 }, "Unit": "°C" } }],
    "BoilingPointRelated": [{ "ItemName": "沸点", "NumericRangeWithUnitAndQualifier": { "ExactValue": { "Value": 78.4 }, "Unit": "°C" } }],
    "FlashPoint": [{ "NumericRangeWithUnitAndQualifier": { "ExactValue": { "Value": 13.0 }, "Unit": "°C" } }],
    "VapourPressure": [{ "NumericRangeWithUnitAndQualifier": { "ExactValue": { "Value": 5.9 }, "Unit": "kPa" } }],
    "Densities": [{ "NumericRangeWithUnitAndQualifier": { "ExactValue": { "Value": 0.789 }, "Unit": "g/cm3" } }],
    "Solubilities": { "WaterSolubility": [{ "AdditionalInfo": { "FullText": ["水に混和する"] } }] },
    "OtherPhysicalChemicalProperty": [{ "ItemName": "その他の物性", "AdditionalInfo": { "FullText": ["テキスト形式の補足情報"] } }]
  },
  "StabilityReactivity": {
    "ReactivityDescription": "反応性についての説明",
    "StabilityDescription": "通常の保管条件で安定",
    "HazardousReactions": { "FullText": "強酸化剤と反応する。" },
    "ConditionsToAvoid": "熱、火花、炎",
    "MaterialsToAvoid": "強酸化剤",
    "HazardousDecompositionProducts": { "Substance": "炭素酸化物" }
  },
  "ToxicologicalInformation": [{
    "AcuteToxicity": { "ExposureRoute": [{ "ExposureRouteName": "経口", "Category": "区分4", "AdditionalInfo": { "FullText": ["LD50 ラット 経口 7060 mg/kg"] } }] },
    "SkinCorrosionIrritation": { "Category": "区分2", "Result": [{ "AdditionalInfo": { "FullText": ["軽度の皮膚刺激性"] } }] },
    "EyeDamageOrIrritation": { "Category": "区分1", "Result": [{ "AdditionalInfo": { "FullText": ["軽度の眼刺激性"] } }] },
    "RespiratorySensitisation": { "Category": "区分1", "Result": [{ "AdditionalInfo": { "FullText": ["呼吸器感作性データ"] } }] },
    "SkinSensitisation": { "Category": "区分1", "Result": [{ "AdditionalInfo": { "FullText": ["皮膚感作性データ"] } }] },
    "GermCellMutagenicity": { "Category": "区分外", "Result": [{ "AdditionalInfo": { "FullText": ["陰性結果"] } }] },
    "Carcinogenicity": { "Category": "分類できない", "Result": [{ "AdditionalInfo": { "FullText": ["データなし"] } }] },
    "ReproductiveToxicity": { "Category": "分類できない", "Result": [{ "AdditionalInfo": { "FullText": ["発生毒性データ"] } }] },
    "SpecificTargetOrganSE": { "Category": "区分3", "TargetOrgan": ["気道"], "AdditionalInfo": { "FullText": ["分類根拠"] } },
    "SpecificTargetOrganRE": { "Category": "区分2", "TargetOrgan": ["腎臓"], "AdditionalInfo": { "FullText": ["分類根拠"] } },
    "AspirationHazard": { "Category": "区分1", "Result": [{ "AdditionalInfo": { "FullText": ["吸引性データ"] } }] },
    "AdditionalToxicologicalInformation": "その他の毒性情報"
  }],
  "EcologicalInformation": [{
    "EcotoxicologicalInformation": {
      "AquaticAcuteToxicity": { "Result": [{ "AdditionalInfo": { "FullText": ["LC50 ラット 96h 10000 mg/L"] } }] },
      "AquaticChronicToxicity": { "Result": [{ "AdditionalInfo": { "FullText": ["NOEC 21d 1000 mg/L"] } }] }
    },
    "PersistenceDegradability": {
      "BiologicalDegradability": "生分解性あり",
      "AbioticDegradation": "光分解：データなし",
      "RapidDegradability": true
    },
    "AdditionalEcotoxInformation": "その他の生態影響情報"
  }],
  "DisposalConsiderations": {
    "FullText": "廃棄物は関係法令に従って処理する。",
    "ProductWaste": ["廃棄物処理法に従い処理する"],
    "PackagingWaste": ["容器はリサイクルまたは適切に廃棄する"]
  },
  "TransportInformation": {
    "InternationalRegulations": [{
      "RegulationName": [{ "TransportationType": "海上輸送(IMDG)", "FullText": "国連番号：UN1170 品名：ETHANOL" }]
    }],
    "DomesticRegulations": [{ "TransportationType": "陸上輸送", "FullText": "消防法：第4類 アルコール類" }]
  },
  "RegulatoryInformation": {
    "OtherLegislation": {
      "Legislation": [{ "LegislationName": "労働安全衛生法", "Regulations": [{ "RegulationName": "名称等の表示", "AdditionalInfo": { "FullText": ["..."] } }] }]
    }
  },
  "OtherInformation": {
    "RelatedDocuments": "参考資料リスト",
    "RevisionInformation": [{ "LastUpdateDate": "YYYY-MM-DD", "FullText": "改訂内容の説明" }],
    "Desclaimer": "免責事項テキスト"
  }
}"#;

pub(super) const TYPO_WARNINGS: &str = r#"
CRITICAL — the following key names look like typos but are REQUIRED exactly as shown in the MHLW schema:
- "HumanExposureAndEmergencyMeasuress"  (two s's at the end — do NOT change to single s)
- "TestGuidline"  (not "TestGuideline" — the 'e' is missing intentionally)
- "Desclaimer"  (not "Disclaimer" — letters are transposed intentionally)
- "gazetteNo"  (lowercase 'g' — do NOT capitalize)
- "Dose/Concentration"  (literal forward-slash in the key name)
Use these malformed spellings exactly. Correcting them will break schema validation."#;
