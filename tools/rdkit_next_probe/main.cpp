// RDKit C++ oracle for the RDKit 2027.03 preview lanes (sulfonium tags,
// wiggly bonds, ring-stereo canonical SMILES). Output evidence only.
//
//   rdkit_next_probe smiles IN.smi OUT.jsonl
//   rdkit_next_probe sdf IN.sdf OUT.jsonl
#include <GraphMol/FileParsers/FileParsers.h>
#include <GraphMol/FileParsers/MolSupplier.h>
#include <GraphMol/RWMol.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>

#include <fstream>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>

namespace {

std::string escape(const std::string &value) {
  std::string result;
  result.reserve(value.size() + 2);
  result.push_back('"');
  constexpr char hex[] = "0123456789abcdef";
  for (unsigned char ch : value) {
    switch (ch) {
      case '"': result += "\\\""; break;
      case '\\': result += "\\\\"; break;
      case '\n': result += "\\n"; break;
      case '\r': result += "\\r"; break;
      case '\t': result += "\\t"; break;
      default:
        if (ch < 0x20) {
          result += "\\u00";
          result += hex[ch >> 4];
          result += hex[ch & 0x0f];
        } else {
          result.push_back(static_cast<char>(ch));
        }
    }
  }
  result.push_back('"');
  return result;
}

void smiles_lane(const std::string &in, std::ostream &out) {
  std::ifstream input(in);
  if (!input) throw std::runtime_error("cannot open " + in);
  std::string line;
  unsigned int row = 0;
  while (std::getline(input, line)) {
    if (!line.empty() && line.back() == '\r') line.pop_back();
    if (line.empty()) continue;
    auto smi = line.substr(0, line.find_first_of(" \t"));
    out << "{\"row\":" << row++ << ",\"input\":" << escape(smi);
    try {
      std::unique_ptr<RDKit::RWMol> mol(RDKit::SmilesToMol(smi));
      if (!mol) {
        out << ",\"error\":\"parse\"}\n";
        continue;
      }
      auto canon = RDKit::MolToSmiles(*mol);
      out << ",\"smiles\":" << escape(canon);
      std::unique_ptr<RDKit::RWMol> again(RDKit::SmilesToMol(canon));
      out << ",\"reparsed\":"
          << (again ? escape(RDKit::MolToSmiles(*again)) : std::string("null"));
      out << "}\n";
    } catch (const std::exception &e) {
      out << ",\"error\":" << escape(e.what()) << "}\n";
    }
  }
}

void sdf_lane(const std::string &in, std::ostream &out) {
  RDKit::SDMolSupplier supplier(in, true, true, true);
  unsigned int row = 0;
  while (!supplier.atEnd()) {
    out << "{\"row\":" << row++;
    try {
      std::unique_ptr<RDKit::ROMol> mol(supplier.next());
      if (!mol) {
        out << ",\"error\":\"parse\"}\n";
        continue;
      }
      out << ",\"smiles\":" << escape(RDKit::MolToSmiles(*mol));
      out << ",\"v2000\":" << escape(RDKit::MolToMolBlock(*mol));
      out << ",\"v3000\":" << escape(RDKit::MolToV3KMolBlock(*mol));
      out << "}\n";
    } catch (const std::exception &e) {
      out << ",\"error\":" << escape(e.what()) << "}\n";
    }
  }
}

}  // namespace

int main(int argc, char **argv) {
  if (argc != 4) {
    std::cerr << "usage: rdkit_next_probe smiles|sdf IN OUT\n";
    return 2;
  }
  std::string mode = argv[1];
  std::ofstream out(argv[3]);
  if (mode == "smiles") {
    smiles_lane(argv[2], out);
  } else if (mode == "sdf") {
    sdf_lane(argv[2], out);
  } else {
    std::cerr << "unknown mode " << mode << "\n";
    return 2;
  }
  return 0;
}
