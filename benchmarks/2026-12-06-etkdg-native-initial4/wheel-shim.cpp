#include <cmath>
#include <cstdint>
#include <dlfcn.h>
#include <vector>

// Diagnostic-only ABI adapters for the pinned RDKit wheel. Never call on
// another ABI or in a process containing valuable state.
struct Bounds {
  virtual ~Bounds() = default;
  virtual double get(unsigned i, unsigned j) const { return data[i * n + j]; }
  unsigned n, cols, size;
  const double* data;
  void* control;
  Bounds(unsigned count, const double* p): n(count),cols(count),size(count*count),data(p),control(nullptr) {}
};
struct Symmetric {
  unsigned n, size;
  double* data;
  void* control;
};
struct Point {
  virtual ~Point() = default;
  virtual double get(unsigned i) const = 0;
  virtual double& at(unsigned i) = 0;
  virtual void normalize() = 0;
  virtual double length() const = 0;
  virtual double lengthSq() const = 0;
  virtual unsigned dimension() const = 0;
  virtual Point* copy() const = 0;
};
struct Point4 final : Point {
  double data[4]{};
  double get(unsigned i) const override {return data[i];}
  double& at(unsigned i) override {return data[i];}
  void normalize() override {double d=length(); if(d) for(auto &x:data)x/=d;}
  double lengthSq() const override {double s=0;for(double x:data)s+=x*x;return s;}
  double length() const override {return std::sqrt(lengthSq());}
  unsigned dimension() const override {return 4;}
  Point* copy() const override {return new Point4(*this);}
};
extern "C" int initial4(const char* dylib, const double* bounds, unsigned n, int seed, double* result, double* distances) {
  if (!dylib || !bounds || !result || !distances || n < 4 || n > 512) return -1;
  void* lib=dlopen(dylib,RTLD_NOW | RTLD_GLOBAL); if (!lib) return -2;
  using Pick=double (*)(const Bounds&, Symmetric&, int);
  using Initial=bool (*)(const Symmetric&, std::vector<Point*>&, bool, unsigned, int);
  auto pick=reinterpret_cast<Pick>(dlsym(lib,"_ZN8DistGeom17pickRandomDistMatERKNS_12BoundsMatrixERN9RDNumeric10SymmMatrixIdEEi"));
  auto initial=reinterpret_cast<Initial>(dlsym(lib,"_ZN8DistGeom20computeInitialCoordsERKN9RDNumeric10SymmMatrixIdEERNSt3__16vectorIPN6RDGeom5PointENS5_9allocatorIS9_EEEEbji"));
  if (!pick || !initial) return -3;
  Bounds b(n,bounds);
  std::vector<double> dist(n*(n+1)/2,0.0); Symmetric sym{n,static_cast<unsigned>(dist.size()),dist.data(),nullptr};
  std::vector<Point4> points(n); std::vector<Point*> ptrs; ptrs.reserve(n); for(auto &p:points)ptrs.push_back(&p);
  pick(b,sym,seed);
  bool ok=initial(sym,ptrs,true,1,0);
  for(unsigned i=0;i<n;i++) for(unsigned j=0;j<4;j++) result[4*i+j]=points[i].data[j];
  for(unsigned i=0;i<dist.size();i++) distances[i]=dist[i];
  return ok ? 1 : 0;
}
