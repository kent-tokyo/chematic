#include <vector>
#include <cstddef>
namespace ForceFields::CrystalFF {
 double getEnergy(const std::vector<double>&,const std::vector<double>&,const std::vector<double>&,double);
 double getdEdPhi(const std::vector<double>&,const std::vector<double>&,const std::vector<double>&,double);
}
extern "C" void evaluate(std::size_t n,const double *h,const double *p,const double *w,double phi,double *out) {
 std::vector<double> heights(h,h+n),positions(p,p+n),widths(w,w+n);
 out[0]=ForceFields::CrystalFF::getEnergy(heights,positions,widths,phi);
 out[1]=ForceFields::CrystalFF::getdEdPhi(heights,positions,widths,phi);
}
