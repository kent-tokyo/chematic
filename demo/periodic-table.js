// Interactive element lookup. All scientific values come from the WASM API.
const symbols = `H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og`.split(' ');
const labels = {
  en: {tab:'Periodic table', title:'Explore the elements', intro:'Choose an element or search by English name, symbol, or atomic number.', search:'Search elements', unavailable:'Element data are unavailable in this build.', missing:'Not available', selected:'Selected element', source:'Data source: PubChem periodic table', group:'Group', period:'Period', category:'Category', configuration:'Electron configuration', oxidation:'Oxidation states', state:'Standard state', electronegativity:'Electronegativity (Pauling)', radius:'Van der Waals radius (pm)', ionization:'First ionization energy (eV)', affinity:'Electron affinity (eV)', melting:'Melting point (K)', boiling:'Boiling point (K)', density:'Density (g/cm³, 0 °C and 1 atm)'},
  ja: {tab:'周期表', title:'元素を調べる', intro:'元素を選ぶか、英語名・元素記号・原子番号で検索できます。', search:'元素を検索', unavailable:'このビルドでは元素データを利用できません。', missing:'データなし', selected:'選択した元素', source:'データ出典：PubChem 周期表', group:'族', period:'周期', category:'分類', configuration:'電子配置', oxidation:'酸化数', state:'標準状態', electronegativity:'電気陰性度（ポーリング尺度）', radius:'ファンデルワールス半径（pm）', ionization:'第一イオン化エネルギー（eV）', affinity:'電子親和力（eV）', melting:'融点（K）', boiling:'沸点（K）', density:'密度（g/cm³、0 °C・1 atm）'},
  zh: {tab:'元素周期表', title:'探索元素', intro:'选择元素，或按英文名称、元素符号、原子序数搜索。', search:'搜索元素', unavailable:'此构建不包含元素数据。', missing:'暂无数据', selected:'所选元素', source:'数据来源：PubChem 元素周期表', group:'族', period:'周期', category:'分类', configuration:'电子排布', oxidation:'氧化态', state:'标准状态', electronegativity:'电负性（鲍林标度）', radius:'范德华半径（pm）', ionization:'第一电离能（eV）', affinity:'电子亲和能（eV）', melting:'熔点（K）', boiling:'沸点（K）', density:'密度（g/cm³，0 °C、1 atm）'},
};
const electronLabels = {
  en: {shells:'Electrons by shell (1–7)', outer:'Outermost-shell electrons', valence:'Group-style valence electrons', note:'Group-style valence is derived from a periodic-table convention; it is not a PubChem value or a prediction of electrons involved in a particular bond.'},
  ja: {shells:'電子殻ごとの電子数（第1〜7殻）', outer:'最外殻の電子数', valence:'族に基づく価電子数', note:'族に基づく価電子数は周期表上の定義から求めた値です。PubChem の値ではなく、個々の結合に参加する電子数を予測するものでもありません。'},
  zh: {shells:'各电子层的电子数（第1至7层）', outer:'最外层电子数', valence:'按族计算的价电子数', note:'按族计算的价电子数由周期表约定推导，并非 PubChem 的数据，也不能预测特定化学键中参与成键的电子数。'},
};
let language = 'en';
let elements = [];
let selected = 'Fe';

function text(id, value) { document.getElementById(id).textContent = value; }
function position(e) {
  if (e.atomic_number >= 58 && e.atomic_number <= 71) return [8, e.atomic_number - 54];
  if (e.atomic_number >= 90 && e.atomic_number <= 103) return [9, e.atomic_number - 86];
  return [e.period, e.group];
}
function showElement(symbol) {
  const e = elements.find(item => item.symbol === symbol);
  if (!e) return;
  selected = symbol;
  const l = labels[language];
  text('periodic-selected', `${e.atomic_number} · ${e.symbol} · ${e.name}`);
  const list = document.getElementById('periodic-properties');
  list.replaceChildren();
  const fields = [['group',e.group],['period',e.period],['category',e.category],['configuration',e.electron_configuration],['shells',Array.isArray(e.electron_shells) ? e.electron_shells.join(' · ') : null],['outer',e.outer_shell_electrons],['valence',e.group_style_valence_electrons],['oxidation',e.oxidation_states],['state',e.standard_state],['electronegativity',e.electronegativity],['radius',e.atomic_radius_pm],['ionization',e.ionization_energy_ev],['affinity',e.electron_affinity_ev],['melting',e.melting_point_k],['boiling',e.boiling_point_k],['density',e.density_g_cm3]];
  for (const [key, value] of fields) {
    const dt = document.createElement('dt'); dt.textContent = electronLabels[language][key] || l[key];
    const dd = document.createElement('dd'); dd.textContent = value == null || value === '' ? l.missing : String(value);
    list.append(dt, dd);
  }
  document.querySelectorAll('.periodic-element').forEach(button => {
    button.setAttribute('aria-pressed', String(button.dataset.symbol === selected));
  });
}
function matchesQuery(e, query) {
  return !query || e.symbol.toLowerCase().includes(query) || e.name.toLowerCase().includes(query) || String(e.atomic_number) === query;
}
function renderGrid() {
  const grid = document.getElementById('periodic-grid');
  grid.replaceChildren();
  const query = document.getElementById('periodic-query').value.trim().toLowerCase();
  for (const e of elements) {
    const [row, column] = position(e);
    const button = document.createElement('button');
    button.type = 'button'; button.className = 'periodic-element'; button.dataset.symbol = e.symbol;
    button.style.gridRow = String(row); button.style.gridColumn = String(column);
    button.setAttribute('aria-label', `${e.atomic_number} ${e.name} (${e.symbol})`);
    button.setAttribute('aria-pressed', String(e.symbol === selected));
    const number = document.createElement('small'); number.textContent = e.atomic_number;
    const symbol = document.createElement('strong'); symbol.textContent = e.symbol;
    button.append(number, symbol);
    button.classList.toggle('periodic-dimmed', !matchesQuery(e, query));
    button.addEventListener('click', () => showElement(e.symbol));
    grid.append(button);
  }
}
export function setPeriodicLanguage(lang) {
  language = labels[lang] ? lang : 'en';
  const l = labels[language];
  text('tb-periodic', l.tab); text('periodic-title', l.title); text('periodic-intro', l.intro);
  text('periodic-search-label', l.search); text('periodic-source', l.source);
  text('periodic-valence-note', electronLabels[language].note);
  document.getElementById('periodic-query').placeholder = l.search;
  document.getElementById('periodic-grid').setAttribute('aria-label', l.tab);
  if (elements.length) showElement(selected);
  else text('periodic-selected', l.unavailable);
}
export function initializePeriodicTable(wasm, lang) {
  if (typeof wasm.element_info_json === 'function') {
    elements = symbols.map(symbol => JSON.parse(wasm.element_info_json(symbol))).filter(Boolean);
    if (elements.length !== 118) elements = [];
  }
  setPeriodicLanguage(lang);
  renderGrid();
  document.getElementById('periodic-query').addEventListener('input', event => {
    const query = event.target.value.trim().toLowerCase();
    const matches = elements.filter(e => matchesQuery(e, query));
    const exact = elements.find(e => [e.symbol.toLowerCase(), e.name.toLowerCase(), String(e.atomic_number)].includes(query));
    if (query && exact) showElement(exact.symbol);
    else if (query && matches.length === 1) showElement(matches[0].symbol);
    renderGrid();
  });
}
