//! Endpoint names as published by GHS, JIS and national adoptions. The first
//! Japanese spelling of each row is the NITE one.

pub(crate) const ENDPOINTS: [(&str, &[&str]); 35] = [
    (
        "explosives",
        &["爆発物", "Explosives", "爆炸物", "폭발성 물질"],
    ),
    (
        "flammable_gas",
        &[
            "可燃性ガス",
            "Flammable gases",
            "Flammable gas",
            "易燃气体",
            "인화성 가스",
        ],
    ),
    (
        "aerosol",
        &["エアゾール", "Aerosols", "Aerosol", "气溶胶", "에어로졸"],
    ),
    (
        "oxidizing_gas",
        &[
            "酸化性ガス",
            "Oxidizing gases",
            "Oxidising gases",
            "Oxidizing gas",
            "氧化性气体",
            "산화성 가스",
        ],
    ),
    (
        "gas_under_pressure",
        &[
            "高圧ガス",
            "Gases under pressure",
            "Gas under pressure",
            "高压气体",
            "加压气体",
            "고압가스",
        ],
    ),
    (
        "flammable_liquid",
        &[
            "引火性液体",
            "Flammable liquids",
            "Flammable liquid",
            "易燃液体",
            "인화성 액체",
        ],
    ),
    (
        "flammable_solid",
        &[
            "可燃性固体",
            "Flammable solids",
            "Flammable solid",
            "易燃固体",
            "인화성 고체",
        ],
    ),
    (
        "self_reactive",
        &[
            "自己反応性化学品",
            "Self-reactive substances and mixtures",
            "自反应物质和混合物",
            "자기반응성 물질 및 혼합물",
        ],
    ),
    (
        "pyrophoric_liquid",
        &[
            "自然発火性液体",
            "Pyrophoric liquids",
            "自燃液体",
            "发火液体",
            "자연발화성 액체",
        ],
    ),
    (
        "pyrophoric_solid",
        &[
            "自然発火性固体",
            "Pyrophoric solids",
            "自燃固体",
            "发火固体",
            "자연발화성 고체",
        ],
    ),
    (
        "self_heating",
        &[
            "自己発熱性化学品",
            "Self-heating substances and mixtures",
            "自热物质和混合物",
            "자기발열성 물질 및 혼합물",
        ],
    ),
    (
        "water_reactive",
        &[
            "水反応可燃性化学品",
            "Substances and mixtures which, in contact with water, emit flammable gases",
            "遇水放出易燃气体的物质和混合物",
            "물반응성 물질 및 혼합물",
        ],
    ),
    (
        "oxidizing_liquid",
        &[
            "酸化性液体",
            "Oxidizing liquids",
            "Oxidising liquids",
            "氧化性液体",
            "산화성 액체",
        ],
    ),
    (
        "oxidizing_solid",
        &[
            "酸化性固体",
            "Oxidizing solids",
            "Oxidising solids",
            "氧化性固体",
            "산화성 고체",
        ],
    ),
    (
        "organic_peroxide",
        &[
            "有機過酸化物",
            "Organic peroxides",
            "有机过氧化物",
            "유기과산화물",
        ],
    ),
    (
        "metal_corrosive",
        &[
            "金属腐食性化学品",
            "Corrosive to metals",
            "Substances and mixtures corrosive to metals",
            "金属腐蚀物",
            "금속부식성 물질",
        ],
    ),
    (
        "desensitized_explosive",
        &[
            "鈍性化爆発物",
            "Desensitized explosives",
            "Desensitised explosives",
            "退敏爆炸物",
            "둔감화된 폭발성 물질",
        ],
    ),
    (
        "acute_toxicity_oral",
        &[
            "急性毒性（経口）",
            "Acute toxicity (oral)",
            "Acute toxicity - oral",
            "急性毒性-经口",
            "급성 독성(경구)",
        ],
    ),
    (
        "acute_toxicity_dermal",
        &[
            "急性毒性（経皮）",
            "Acute toxicity (dermal)",
            "Acute toxicity - dermal",
            "急性毒性-经皮",
            "급성 독성(경피)",
        ],
    ),
    (
        "acute_toxicity_inhalation_gas",
        &[
            "急性毒性（吸入：ガス）",
            "Acute toxicity (inhalation: gas)",
            "急性毒性-吸入(气体)",
            "급성 독성(흡입: 가스)",
        ],
    ),
    (
        "acute_toxicity_inhalation_vapour",
        &[
            "急性毒性（吸入：蒸気）",
            "Acute toxicity (inhalation: vapour)",
            "Acute toxicity (inhalation: vapor)",
            "急性毒性-吸入(蒸气)",
            "급성 독성(흡입: 증기)",
        ],
    ),
    (
        "acute_toxicity_inhalation_dust_mist",
        &[
            "急性毒性（吸入：粉塵、ミスト）",
            "Acute toxicity (inhalation: dust and mist)",
            "急性毒性-吸入(粉尘和雾)",
            "급성 독성(흡입: 분진/미스트)",
        ],
    ),
    (
        "skin_corrosion_irritation",
        &[
            "皮膚腐食性／刺激性",
            "Skin corrosion/irritation",
            "皮肤腐蚀/刺激",
            "피부 부식성/자극성",
        ],
    ),
    (
        "serious_eye_damage_irritation",
        &[
            "眼に対する重篤な損傷性／眼刺激性",
            "Serious eye damage/eye irritation",
            "严重眼损伤/眼刺激",
            "심한 눈 손상성/자극성",
        ],
    ),
    (
        "respiratory_sensitization",
        &[
            "呼吸器感作性",
            "Respiratory sensitization",
            "Respiratory sensitisation",
            "呼吸道致敏",
            "호흡기 과민성",
        ],
    ),
    (
        "skin_sensitization",
        &[
            "皮膚感作性",
            "Skin sensitization",
            "Skin sensitisation",
            "皮肤致敏",
            "피부 과민성",
        ],
    ),
    (
        "germ_cell_mutagenicity",
        &[
            "生殖細胞変異原性",
            "Germ cell mutagenicity",
            "生殖细胞致突变性",
            "생식세포 변이원성",
        ],
    ),
    (
        "carcinogenicity",
        &["発がん性", "Carcinogenicity", "致癌性", "발암성"],
    ),
    (
        "reproductive_toxicity",
        &[
            "生殖毒性",
            "Reproductive toxicity",
            "Toxic to reproduction",
            "생식독성",
        ],
    ),
    (
        "stot_single",
        &[
            "特定標的臓器毒性（単回暴露）",
            "特定標的臓器毒性（単回ばく露）",
            "Specific target organ toxicity - single exposure",
            "Specific target organ toxicity (single exposure)",
            "STOT SE",
            "特异性靶器官毒性-一次接触",
            "특정표적장기 독성(1회 노출)",
        ],
    ),
    (
        "stot_repeated",
        &[
            "特定標的臓器毒性（反復暴露）",
            "特定標的臓器毒性（反復ばく露）",
            "Specific target organ toxicity - repeated exposure",
            "Specific target organ toxicity (repeated exposure)",
            "STOT RE",
            "特异性靶器官毒性-反复接触",
            "특정표적장기 독성(반복 노출)",
        ],
    ),
    (
        "aspiration_hazard",
        &[
            "誤えん有害性",
            "吸引性呼吸器有害性",
            "Aspiration hazard",
            "吸入危害",
            "흡인 유해성",
        ],
    ),
    (
        "aquatic_acute",
        &[
            "水生環境有害性 短期（急性）",
            "水生環境有害性（急性）",
            "Hazardous to the aquatic environment - short-term (acute)",
            "Aquatic acute",
            "危害水生环境-急性危害",
            "급성 수생환경 유해성",
        ],
    ),
    (
        "aquatic_chronic",
        &[
            "水生環境有害性 長期（慢性）",
            "水生環境有害性（慢性）",
            "Hazardous to the aquatic environment - long-term (chronic)",
            "Aquatic chronic",
            "危害水生环境-长期危害",
            "만성 수생환경 유해성",
        ],
    ),
    (
        "ozone_layer",
        &[
            "オゾン層への有害性",
            "Hazardous to the ozone layer",
            "危害臭氧层",
            "오존층 유해성",
        ],
    ),
];
