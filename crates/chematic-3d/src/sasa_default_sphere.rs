const DEFAULT_SPHERE_DIRECTIONS: [Point3; 100] = [
    Point3 {
        x: f64::from_bits(0x0000000000000000),
        y: f64::from_bits(0x3ff0000000000000),
        z: f64::from_bits(0x0000000000000000),
    },
    Point3 {
        x: f64::from_bits(0xbfc2e02c94d7d6bc),
        y: f64::from_bits(0x3fef5a814afd6a05),
        z: f64::from_bits(0x3fc14aaad74f2bde),
    },
    Point3 {
        x: f64::from_bits(0x3f9930bd4b50cd0e),
        y: f64::from_bits(0x3feeb50295fad40a),
        z: f64::from_bits(0xbfd1f080f47e72a8),
    },
    Point3 {
        x: f64::from_bits(0x3fcab34e2fc1cb5c),
        y: f64::from_bits(0x3fee0f83e0f83e10),
        z: f64::from_bits(0x3fd169b90699bb59),
    },
    Point3 {
        x: f64::from_bits(0xbfd8d18cb217892c),
        y: f64::from_bits(0x3fed6a052bf5a815),
        z: f64::from_bits(0xbfb18f69f205952c),
    },
    Point3 {
        x: f64::from_bits(0x3fd7a686c5261a6e),
        y: f64::from_bits(0x3fecc48676f3121a),
        z: f64::from_bits(0xbfce16c9cb48ba15),
    },
    Point3 {
        x: f64::from_bits(0xbfbfb705a5482855),
        y: f64::from_bits(0x3fec1f07c1f07c1f),
        z: f64::from_bits(0x3fdd7e96decefe7e),
    },
    Point3 {
        x: f64::from_bits(0xbfce3eda4a27fcce),
        y: f64::from_bits(0x3feb79890cede624),
        z: f64::from_bits(0xbfdd1e3223307516),
    },
    Point3 {
        x: f64::from_bits(0x3fe0625970cd6bdc),
        y: f64::from_bits(0x3fead40a57eb5029),
        z: f64::from_bits(0x3fc7ef142330ae53),
    },
    Point3 {
        x: f64::from_bits(0xbfe101bb2fb4705f),
        y: f64::from_bits(0x3fea2e8ba2e8ba2e),
        z: f64::from_bits(0x3fcc14a0b70fc423),
    },
    Point3 {
        x: f64::from_bits(0x3fd059372c8e5a22),
        y: f64::from_bits(0x3fe9890cede62434),
        z: f64::from_bits(0xbfe177c7ff47be32),
    },
    Point3 {
        x: f64::from_bits(0x3fc8140b37fabf97),
        y: f64::from_bits(0x3fe8e38e38e38e39),
        z: f64::from_bits(0x3fe330fc5a7e2185),
    },
    Point3 {
        x: f64::from_bits(0xbfe2128c732132db),
        y: f64::from_bits(0x3fe83e0f83e0f83e),
        z: f64::from_bits(0xbfd4f25be771bf28),
    },
    Point3 {
        x: f64::from_bits(0x3fe51c81b8cf24f6),
        y: f64::from_bits(0x3fe79890cede6243),
        z: f64::from_bits(0xbfc290a99e4c8897),
    },
    Point3 {
        x: f64::from_bits(0xbfd9a6cce2faebef),
        y: f64::from_bits(0x3fe6f31219dbcc48),
        z: f64::from_bits(0x3fe23e4c829b9e67),
    },
    Point3 {
        x: f64::from_bits(0xbfb79779da674429),
        y: f64::from_bits(0x3fe64d9364d9364e),
        z: f64::from_bits(0xbfe6c1c70521bc4d),
    },
    Point3 {
        x: f64::from_bits(0x3fe2038a08e9ccc7),
        y: f64::from_bits(0x3fe5a814afd6a052),
        z: f64::from_bits(0x3fde5d3861778cdf),
    },
    Point3 {
        x: f64::from_bits(0xbfe81db1b2a48f40),
        y: f64::from_bits(0x3fe50295fad40a58),
        z: f64::from_bits(0x3f9fe9a6fe595653),
    },
    Point3 {
        x: f64::from_bits(0x3fe17f3fd467b2de),
        y: f64::from_bits(0x3fe45d1745d1745d),
        z: f64::from_bits(0xbfe169738be9f2a8),
    },
    Point3 {
        x: f64::from_bits(0xbfa2a091af57ca63),
        y: f64::from_bits(0x3fe3b79890cede62),
        z: f64::from_bits(0x3fe92d4b3eeb9869),
    },
    Point3 {
        x: f64::from_bits(0xbfe076c5f120fd6b),
        y: f64::from_bits(0x3fe31219dbcc4868),
        z: f64::from_bits(0xbfe3bab4f97acdbe),
    },
    Point3 {
        x: f64::from_bits(0x3fe9ee215491a112),
        y: f64::from_bits(0x3fe26c9b26c9b26c),
        z: f64::from_bits(0x3fbbe9354ed8f991),
    },
    Point3 {
        x: f64::from_bits(0xbfe5d74278bd3735),
        y: f64::from_bits(0x3fe1c71c71c71c72),
        z: f64::from_bits(0x3fde648173b221c4),
    },
    Point3 {
        x: f64::from_bits(0x3fc7ba893819ff06),
        y: f64::from_bits(0x3fe1219dbcc48677),
        z: f64::from_bits(0xbfea5e7afb93908a),
    },
    Point3 {
        x: f64::from_bits(0x3fdb45c4952a858f),
        y: f64::from_bits(0x3fe07c1f07c1f07c),
        z: f64::from_bits(0x3fe7cc0ed6865605),
    },
    Point3 {
        x: f64::from_bits(0xbfea7d76de21503c),
        y: f64::from_bits(0x3fdfad40a57eb502),
        z: f64::from_bits(0xbfd0e6f1b4d50c1a),
    },
    Point3 {
        x: f64::from_bits(0x3fe991233dd9ad32),
        y: f64::from_bits(0x3fde62433b79890c),
        z: f64::from_bits(0xbfd7a00a0a7597e7),
    },
    Point3 {
        x: f64::from_bits(0xbfd60206d0607874),
        y: f64::from_bits(0x3fdd1745d1745d18),
        z: f64::from_bits(0x3fea4b1bfa51440b),
    },
    Point3 {
        x: f64::from_bits(0xbfd382d37c567e2b),
        y: f64::from_bits(0x3fdbcc48676f3122),
        z: f64::from_bits(0xbfeb1f71cb8e0ea4),
    },
    Point3 {
        x: f64::from_bits(0x3fe9c8617685bb3b),
        y: f64::from_bits(0x3fda814afd6a052c),
        z: f64::from_bits(0x3fdb19f342fc33b0),
    },
    Point3 {
        x: f64::from_bits(0xbfec70dd3084cbee),
        y: f64::from_bits(0x3fd9364d9364d936),
        z: f64::from_bits(0x3fcdfcd97cba9740),
    },
    Point3 {
        x: f64::from_bits(0x3fe00d7b477d31ea),
        y: f64::from_bits(0x3fd7eb50295fad40),
        z: f64::from_bits(0xbfe8f730227b0e60),
    },
    Point3 {
        x: f64::from_bits(0x3fc447b2bf5ebb0a),
        y: f64::from_bits(0x3fd6a052bf5a814a),
        z: f64::from_bits(0x3fed804066b56f8b),
    },
    Point3 {
        x: f64::from_bits(0xbfe7da5f1aeeab31),
        y: f64::from_bits(0x3fd5555555555556),
        z: f64::from_bits(0xbfe2791e0883ff14),
    },
    Point3 {
        x: f64::from_bits(0x3fee4975a08356a5),
        y: f64::from_bits(0x3fd40a57eb502960),
        z: f64::from_bits(0xbfb412ddbc3322b0),
    },
    Point3 {
        x: f64::from_bits(0xbfe4c6fdc28ec0f4),
        y: f64::from_bits(0x3fd2bf5a814afd6a),
        z: f64::from_bits(0x3fe675ac76ac9e8f),
    },
    Point3 {
        x: f64::from_bits(0x3f73395520b5abec),
        y: f64::from_bits(0x3fd1745d1745d174),
        z: f64::from_bits(0xbfeec95bddc17de1),
    },
    Point3 {
        x: f64::from_bits(0x3fe4cdb29766661d),
        y: f64::from_bits(0x3fd0295fad40a57e),
        z: f64::from_bits(0x3fe6eecde883c900),
    },
    Point3 {
        x: f64::from_bits(0xbfeefddabf1902d2),
        y: f64::from_bits(0x3fcdbcc48676f314),
        z: f64::from_bits(0xbfb6fa7679f577c8),
    },
    Point3 {
        x: f64::from_bits(0x3fe8e8eb1f901192),
        y: f64::from_bits(0x3fcb26c9b26c9b28),
        z: f64::from_bits(0xbfe2e7da8f57f72b),
    },
    Point3 {
        x: f64::from_bits(0xbfc67be8c279b1c7),
        y: f64::from_bits(0x3fc890cede62433c),
        z: f64::from_bits(0x3feee5e45079674c),
    },
    Point3 {
        x: f64::from_bits(0xbfe0ca4bf67a4107),
        y: f64::from_bits(0x3fc5fad40a57eb50),
        z: f64::from_bits(0xbfeaae6c66e783ed),
    },
    Point3 {
        x: f64::from_bits(0x3fee81749b02e18b),
        y: f64::from_bits(0x3fc364d9364d9364),
        z: f64::from_bits(0x3fd0b87ef7386658),
    },
    Point3 {
        x: f64::from_bits(0xbfec393345642f6b),
        y: f64::from_bits(0x3fc0cede62433b78),
        z: f64::from_bits(0x3fdcf7b4fcdab6ee),
    },
    Point3 {
        x: f64::from_bits(0x3fd61c1698d3b863),
        y: f64::from_bits(0x3fbc71c71c71c720),
        z: f64::from_bits(0xbfedd18ee182ecd5),
    },
    Point3 {
        x: f64::from_bits(0x3fd807e31d8da2f3),
        y: f64::from_bits(0x3fb745d1745d1748),
        z: f64::from_bits(0x3fed83fa95c90fe0),
    },
    Point3 {
        x: f64::from_bits(0xbfecd83879f42c73),
        y: f64::from_bits(0x3fb219dbcc486770),
        z: f64::from_bits(0xbfdb570a36fc6829),
    },
    Point3 {
        x: f64::from_bits(0x3fee8a63a06e981c),
        y: f64::from_bits(0x3fa9dbcc48676f30),
        z: f64::from_bits(0xbfd2d4fc62e0c0cf),
    },
    Point3 {
        x: f64::from_bits(0xbfe02c27f7cec8aa),
        y: f64::from_bits(0x3f9f07c1f07c1f00),
        z: f64::from_bits(0x3feb9871439d795b),
    },
    Point3 {
        x: f64::from_bits(0xbfcadf5e5afd0655),
        y: f64::from_bits(0x3f84afd6a052bf40),
        z: f64::from_bits(0xbfef490142a0c8db),
    },
    Point3 {
        x: f64::from_bits(0x3fea1629c5228b6a),
        y: f64::from_bits(0xbf84afd6a052bf80),
        z: f64::from_bits(0x3fe287dab3507a94),
    },
    Point3 {
        x: f64::from_bits(0xbfefbd60f2b16867),
        y: f64::from_bits(0xbf9f07c1f07c1f00),
        z: f64::from_bits(0x3fbfa533d00a7a9d),
    },
    Point3 {
        x: f64::from_bits(0x3fe4b7072fd7ee16),
        y: f64::from_bits(0xbfa9dbcc48676f40),
        z: f64::from_bits(0xbfe8563708995de1),
    },
    Point3 {
        x: f64::from_bits(0x3fa29cbb0e8b7db2),
        y: f64::from_bits(0xbfb219dbcc486770),
        z: f64::from_bits(0x3fefe6117cd01d00),
    },
    Point3 {
        x: f64::from_bits(0xbfe65e4455e0267e),
        y: f64::from_bits(0xbfb745d1745d1740),
        z: f64::from_bits(0xbfe6b2b081fe84a0),
    },
    Point3 {
        x: f64::from_bits(0x3fefc2a760dc3944),
        y: f64::from_bits(0xbfbc71c71c71c720),
        z: f64::from_bits(0x3fa9fb9cdc57fff7),
    },
    Point3 {
        x: f64::from_bits(0xbfe87487a69c6815),
        y: f64::from_bits(0xbfc0cede62433b78),
        z: f64::from_bits(0x3fe434c2f55134be),
    },
    Point3 {
        x: f64::from_bits(0x3fc17b9c76a71b18),
        y: f64::from_bits(0xbfc364d9364d9368),
        z: f64::from_bits(0xbfef53bec5239e88),
    },
    Point3 {
        x: f64::from_bits(0x3fe1e0d82edef892),
        y: f64::from_bits(0xbfc5fad40a57eb50),
        z: f64::from_bits(0x3fe9f6fe8e10b474),
    },
    Point3 {
        x: f64::from_bits(0xbfee9afafdd1d288),
        y: f64::from_bits(0xbfc890cede624338),
        z: f64::from_bits(0xbfcc2b3e2578aaa2),
    },
    Point3 {
        x: f64::from_bits(0x3feb3559472e2618),
        y: f64::from_bits(0xbfcb26c9b26c9b28),
        z: f64::from_bits(0xbfded49387fe96dd),
    },
    Point3 {
        x: f64::from_bits(0xbfd3356c7861036c),
        y: f64::from_bits(0xbfcdbcc48676f310),
        z: f64::from_bits(0x3fed9b03b5229fd6),
    },
    Point3 {
        x: f64::from_bits(0xbfd9b2d25c4721f7),
        y: f64::from_bits(0xbfd0295fad40a580),
        z: f64::from_bits(0xbfec2bbd1a53f5db),
    },
    Point3 {
        x: f64::from_bits(0x3fec577fcdc04a1c),
        y: f64::from_bits(0xbfd1745d1745d174),
        z: f64::from_bits(0x3fd80c4e62890630),
    },
    Point3 {
        x: f64::from_bits(0xbfecd73d6c0ae877),
        y: f64::from_bits(0xbfd2bf5a814afd6c),
        z: f64::from_bits(0x3fd46dfbf12b8d11),
    },
    Point3 {
        x: f64::from_bits(0x3fdc8a1e06158cc5),
        y: f64::from_bits(0xbfd40a57eb502960),
        z: f64::from_bits(0xbfead50e27c07586),
    },
    Point3 {
        x: f64::from_bits(0x3fce30be72a59c18),
        y: f64::from_bits(0xbfd5555555555554),
        z: f64::from_bits(0x3fed35e645650ae4),
    },
    Point3 {
        x: f64::from_bits(0xbfe9193c827b14e8),
        y: f64::from_bits(0xbfd6a052bf5a814c),
        z: f64::from_bits(0xbfe04fd135f437b1),
    },
    Point3 {
        x: f64::from_bits(0x3fed46c46739b0b8),
        y: f64::from_bits(0xbfd7eb50295fad40),
        z: f64::from_bits(0xbfc389bd70c28957),
    },
    Point3 {
        x: f64::from_bits(0xbfe21f5c8cb30c50),
        y: f64::from_bits(0xbfd9364d9364d938),
        z: f64::from_bits(0x3fe72a7ccb952c26),
    },
    Point3 {
        x: f64::from_bits(0xbfb21b1599cacd69),
        y: f64::from_bits(0xbfda814afd6a052c),
        z: f64::from_bits(0xbfed09ead3dd9ea2),
    },
    Point3 {
        x: f64::from_bits(0x3fe5101948a40848),
        y: f64::from_bits(0xbfdbcc48676f3120),
        z: f64::from_bits(0x3fe3ad3ce00a5867),
    },
    Point3 {
        x: f64::from_bits(0xbfec8075c098af6b),
        y: f64::from_bits(0xbfdd1745d1745d18),
        z: f64::from_bits(0xbf81cc36e0497725),
    },
    Point3 {
        x: f64::from_bits(0x3fe4f3a9d2b63222),
        y: f64::from_bits(0xbfde62433b79890c),
        z: f64::from_bits(0xbfe2d2283115fd33),
    },
    Point3 {
        x: f64::from_bits(0xbfb59bbcd96a860b),
        y: f64::from_bits(0xbfdfad40a57eb504),
        z: f64::from_bits(0x3febac8ae3bcf3e1),
    },
    Point3 {
        x: f64::from_bits(0xbfe0797f89047d57),
        y: f64::from_bits(0xbfe07c1f07c1f07c),
        z: f64::from_bits(0xbfe5ed9181b6bfcb),
    },
    Point3 {
        x: f64::from_bits(0x3fea915713b67be5),
        y: f64::from_bits(0xbfe1219dbcc48676),
        z: f64::from_bits(0x3fc3de76bb46c867),
    },
    Point3 {
        x: f64::from_bits(0xbfe6969df08f7ae2),
        y: f64::from_bits(0xbfe1c71c71c71c72),
        z: f64::from_bits(0x3fdc1f54d0fcafed),
    },
    Point3 {
        x: f64::from_bits(0x3fcc275ce39f4d78),
        y: f64::from_bits(0xbfe26c9b26c9b26c),
        z: f64::from_bits(0xbfe93309222fad2f),
    },
    Point3 {
        x: f64::from_bits(0x3fd73dc2dcb91008),
        y: f64::from_bits(0xbfe31219dbcc4868),
        z: f64::from_bits(0x3fe6eb3345f89f33),
    },
    Point3 {
        x: f64::from_bits(0xbfe796c9c2e693e1),
        y: f64::from_bits(0xbfe3b79890cede62),
        z: f64::from_bits(0xbfd1c0bebd2de1ab),
    },
    Point3 {
        x: f64::from_bits(0x3fe6e863b40b0d64),
        y: f64::from_bits(0xbfe45d1745d1745e),
        z: f64::from_bits(0xbfd264123371c426),
    },
    Point3 {
        x: f64::from_bits(0xbfd4e2d18be6fa08),
        y: f64::from_bits(0xbfe50295fad40a58),
        z: f64::from_bits(0x3fe5c2b00aa7fdbe),
    },
    Point3 {
        x: f64::from_bits(0xbfcb52ea30136fd9),
        y: f64::from_bits(0xbfe5a814afd6a052),
        z: f64::from_bits(0xbfe68bd38e9a9567),
    },
    Point3 {
        x: f64::from_bits(0x3fe3bdb175a07a09),
        y: f64::from_bits(0xbfe64d9364d9364e),
        z: f64::from_bits(0x3fd765ec3aa813b1),
    },
    Point3 {
        x: f64::from_bits(0xbfe5d38353499863),
        y: f64::from_bits(0xbfe6f31219dbcc48),
        z: f64::from_bits(0x3fc24d7a7cac4871),
    },
    Point3 {
        x: f64::from_bits(0x3fd93511cb3712e0),
        y: f64::from_bits(0xbfe79890cede6244),
        z: f64::from_bits(0xbfe18f8aed68080b),
    },
    Point3 {
        x: f64::from_bits(0x3fb3db5237430f2c),
        y: f64::from_bits(0xbfe83e0f83e0f83e),
        z: f64::from_bits(0x3fe4bd6b19ce14dc),
    },
    Point3 {
        x: f64::from_bits(0xbfde813930cfbcce),
        y: f64::from_bits(0xbfe8e38e38e38e38),
        z: f64::from_bits(0xbfda390480619584),
    },
    Point3 {
        x: f64::from_bits(0x3fe346ba7352e13b),
        y: f64::from_bits(0xbfe9890cede62434),
        z: f64::from_bits(0xbf937b6407b68e2f),
    },
    Point3 {
        x: f64::from_bits(0xbfda55c83ee0f215),
        y: f64::from_bits(0xbfea2e8ba2e8ba2e),
        z: f64::from_bits(0x3fd9b35042abf50b),
    },
    Point3 {
        x: f64::from_bits(0x3f9f3890953aaf67),
        y: f64::from_bits(0xbfead40a57eb502a),
        z: f64::from_bits(0xbfe16a4e96416300),
    },
    Point3 {
        x: f64::from_bits(0x3fd4c68352beb4c7),
        y: f64::from_bits(0xbfeb79890cede624),
        z: f64::from_bits(0x3fd96542df0193d7),
    },
    Point3 {
        x: f64::from_bits(0xbfde3a4906baff76),
        y: f64::from_bits(0xbfec1f07c1f07c20),
        z: f64::from_bits(0xbfb1789462c4f905),
    },
    Point3 {
        x: f64::from_bits(0x3fd729edd95fb676),
        y: f64::from_bits(0xbfecc48676f3121a),
        z: f64::from_bits(0xbfcf9134738c9f14),
    },
    Point3 {
        x: f64::from_bits(0xbfb715ed08492a53),
        y: f64::from_bits(0xbfed6a052bf5a814),
        z: f64::from_bits(0x3fd888bd49db7fe1),
    },
    Point3 {
        x: f64::from_bits(0xbfc5720cb4102bad),
        y: f64::from_bits(0xbfee0f83e0f83e10),
        z: f64::from_bits(0xbfd324a949bfc52d),
    },
    Point3 {
        x: f64::from_bits(0x3fd11a2eb98909f6),
        y: f64::from_bits(0xbfeeb50295fad40a),
        z: f64::from_bits(0x3fb68fe3236307a4),
    },
    Point3 {
        x: f64::from_bits(0xbfc757879cf6bd84),
        y: f64::from_bits(0xbfef5a814afd6a06),
        z: f64::from_bits(0x3fb504d4b1d332b2),
    },
    Point3 {
        x: f64::from_bits(0x0000000000000000),
        y: f64::from_bits(0xbff0000000000000),
        z: f64::from_bits(0x0000000000000000),
    },
];
