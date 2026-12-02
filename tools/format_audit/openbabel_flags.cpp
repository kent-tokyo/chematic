// Query the advertised capabilities and registered object identity of format
// IDs supplied one per stdin line. Build against the Open Babel under audit:
// c++ -std=c++17 openbabel_flags.cpp $(pkg-config --cflags --libs openbabel-3) -o openbabel_flags
#include <openbabel/format.h>
#include <openbabel/obconversion.h>

#include <iostream>
#include <map>
#include <string>

int main() {
  std::map<OpenBabel::OBFormat *, unsigned> object_ids;
  std::string id;
  while (std::getline(std::cin, id)) {
    auto *format = OpenBabel::OBConversion::FindFormat(id);
    if (!format) {
      std::cerr << "Unknown format ID: " << id << '\n';
      return 1;
    }
    auto [it, inserted] = object_ids.emplace(format, object_ids.size() + 1);
    (void)inserted;
    const auto flags = format->Flags();
    std::cout << id << '\t' << ((flags & NOTREADABLE) ? 0 : 1) << '\t'
              << ((flags & NOTWRITABLE) ? 0 : 1) << '\t' << it->second << '\n';
  }
}
