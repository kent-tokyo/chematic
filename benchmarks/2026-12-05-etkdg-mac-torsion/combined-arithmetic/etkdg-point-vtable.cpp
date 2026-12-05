#include <cmath>
#include <cstdlib>
class Point {public: virtual ~Point() {} virtual double operator[](unsigned) const =0; virtual double& operator[](unsigned)=0;virtual void normalize()=0;virtual double length()const=0;virtual double lengthSq()const=0;virtual unsigned dimension()const=0;virtual Point* copy()const=0;};
class Point3D:public Point {public: double x=0,y=0,z=0; double operator[](unsigned i)const override {if(i>2)std::abort();return i == 0 ? x : i == 1 ? y : z;} double& operator[](unsigned i)override{if(i>2)std::abort();return i == 0 ? x : i == 1 ? y : z;} void normalize()override{double d=length();x/=d;y/=d;z/=d;} double length()const override{return std::sqrt(lengthSq());} double lengthSq()const override{return x*x+y*y+z*z;} unsigned dimension()const override{return 3;} Point* copy()const override{return new Point3D(*this);}};
extern "C" void* point_vtable(){static Point3D p;return *(void**)&p;}
