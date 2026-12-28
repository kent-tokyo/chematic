//! Standard keys for section 9 property names. The source name is kept.
use chematic_resolver::normalize_name;

const PROPERTIES: [(&str, &[&str]); 12] = [
    (
        "flash_point",
        &["引火点", "Flash point", "闪点", "閃點", "인화점"],
    ),
    (
        "boiling_point",
        &[
            "沸点",
            "初留点及び沸騰範囲",
            "沸点又は初留点及び沸点範囲",
            "Boiling point",
            "Initial boiling point and boiling range",
            "沸點",
            "끓는점",
        ],
    ),
    (
        "melting_point",
        &[
            "融点",
            "融点／凝固点",
            "融点・凝固点",
            "Melting point",
            "Melting point/freezing point",
            "熔点",
            "녹는점",
        ],
    ),
    (
        "auto_ignition_temperature",
        &[
            "自然発火点",
            "発火点",
            "Auto-ignition temperature",
            "Autoignition temperature",
            "自燃温度",
            "자연발화온도",
        ],
    ),
    ("density", &["密度", "Density", "밀도"]),
    (
        "relative_density",
        &[
            "相対密度",
            "比重",
            "Relative density",
            "Specific gravity",
            "相对密度",
            "비중",
        ],
    ),
    (
        "vapor_pressure",
        &[
            "蒸気圧",
            "Vapor pressure",
            "Vapour pressure",
            "蒸气压",
            "증기압",
        ],
    ),
    (
        "relative_vapor_density",
        &[
            "相対ガス密度",
            "蒸気密度",
            "Vapor density",
            "Relative vapour density",
            "蒸气密度",
            "증기밀도",
        ],
    ),
    (
        "kinematic_viscosity",
        &[
            "動粘性率",
            "動粘度",
            "Kinematic viscosity",
            "运动黏度",
            "동점도",
        ],
    ),
    ("ph", &["pH", "ｐＨ"]),
    (
        "water_solubility",
        &[
            "水への溶解度",
            "水溶解度",
            "Water solubility",
            "Solubility in water",
            "水溶性",
            "수용해도",
        ],
    ),
    (
        "partition_coefficient",
        &[
            "n-オクタノール／水分配係数",
            "n-オクタノール/水分配係数",
            "log Pow",
            "Partition coefficient n-octanol/water",
            "辛醇/水分配系数",
            "옥탄올/물 분배계수",
        ],
    ),
];

fn form(name: &str) -> String {
    normalize_name(name)
        .chars()
        .filter(|c| c.is_alphanumeric())
        .flat_map(char::to_lowercase)
        .collect()
}

/// Key of a physical or chemical property written in Japanese, English,
/// Chinese or Korean. Unknown names return `None`.
pub fn property_key(name: &str) -> Option<&'static str> {
    let wanted = form(name);
    PROPERTIES
        .iter()
        .find(|(_, names)| names.iter().any(|n| form(n) == wanted))
        .map(|(key, _)| *key)
}
