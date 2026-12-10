cmake_minimum_required(VERSION 3.18)
project(rdkit_next_probe LANGUAGES CXX)

# RDKit's installed rdkit_base target can reference Eigen even with the
# descriptors3D feature disabled; load the imported target first.
find_package(Eigen3 REQUIRED NO_MODULE)
find_package(RDKit REQUIRED CONFIG)

add_executable(rdkit_next_probe main.cpp)
target_compile_features(rdkit_next_probe PRIVATE cxx_std_20)
target_link_libraries(rdkit_next_probe PRIVATE
  RDKit::SmilesParse
  RDKit::FileParsers
  RDKit::GraphMol
)
