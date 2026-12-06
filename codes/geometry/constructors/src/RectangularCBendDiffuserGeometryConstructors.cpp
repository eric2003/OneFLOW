#include "RectangularCBendDiffuserGeometryConstructors.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>
namespace ONEFLOW { namespace {
constexpr double pi=3.14159265358979323846;
double TotalAngle(const RectangularCBendDiffuserParameters&p){double a=0;for(double x:p.arcAnglesDegrees)a+=x;return a*pi/180.0;}
std::pair<double,double> SectionAt(double s,const std::vector<RectangularCBendSectionStation>&v){
 if(s<v.front().arcLength-1e-10||s>v.back().arcLength+1e-10)throw std::invalid_argument("C-bend sample outside section stations");
 for(std::size_t i=0;i+1<v.size();++i){const auto&a=v[i];const auto&b=v[i+1];if(s<=b.arcLength+1e-10){double f=std::clamp((s-a.arcLength)/(b.arcLength-a.arcLength),0.0,1.0);return {a.width+f*(b.width-a.width),a.height+f*(b.height-a.height)};}}
 return {v.back().width,v.back().height};
}
std::vector<StlSweepStation> Sample(const RectangularCBendDiffuserParameters&p){
 std::vector<double>b{0};for(double a:p.arcAnglesDegrees)b.push_back(b.back()+a*pi/180.0);
 std::vector<double> angles;for(std::size_t j=0;j+1<b.size();++j)for(int i=0;i<p.arcDivisionsPerSegment;++i)angles.push_back(b[j]+(b[j+1]-b[j])*i/p.arcDivisionsPerSegment);angles.push_back(b.back());
 std::vector<StlSweepStation> out;out.reserve(angles.size());
 for(double t:angles){double sn=std::sin(t),cs=std::cos(t);auto[w,h]=SectionAt(p.centerlineRadius*t,p.sectionStations);StlSweepStation q;
 q.center={p.centerlineRadius*sn,p.centerlineRadius*(1-cs),0};q.tangent={cs,sn,0};q.normal={-sn,cs,0};
 q.profile={{-w/2,-h/2},{w/2,-h/2},{w/2,h/2},{-w/2,h/2}};out.push_back(std::move(q));}return out;
}}
void ValidateRectangularCBendDiffuserParameters(const RectangularCBendDiffuserParameters&p){
 if(!std::isfinite(p.centerlineRadius)||p.centerlineRadius<=0)throw std::invalid_argument("centerline_radius must be finite and positive");
 if(p.arcAnglesDegrees.empty())throw std::invalid_argument("arc_angles_degrees must not be empty");
 for(double a:p.arcAnglesDegrees)if(!std::isfinite(a)||a<=0)throw std::invalid_argument("arc angles must be finite and positive");
 if(TotalAngle(p)>=2*pi)throw std::invalid_argument("C-bend turn must be less than 360 degrees");
 if(p.arcDivisionsPerSegment<1)throw std::invalid_argument("arc_divisions_per_segment must be positive");
 if(p.sectionStations.size()<2)throw std::invalid_argument("C-bend requires at least two section stations");
 for(std::size_t i=0;i<p.sectionStations.size();++i){const auto&s=p.sectionStations[i];
 if(!std::isfinite(s.arcLength)||!std::isfinite(s.width)||!std::isfinite(s.height)||s.width<=0||s.height<=0)throw std::invalid_argument("section stations must be finite with positive dimensions");
 if(i&&s.arcLength<=p.sectionStations[i-1].arcLength)throw std::invalid_argument("section arc lengths must be strictly increasing");}
 double length=p.centerlineRadius*TotalAngle(p),scale=std::max(1.0,length);
 if(std::abs(p.sectionStations.front().arcLength)>1e-10*scale||std::abs(p.sectionStations.back().arcLength-length)>1e-9*scale)throw std::invalid_argument("section stations must span the curved centreline");
}
double ComputeRectangularCBendDiffuserAnalyticVolume(const RectangularCBendDiffuserParameters&p){
 ValidateRectangularCBendDiffuserParameters(p);double v=0;for(std::size_t i=0;i+1<p.sectionStations.size();++i){const auto&a=p.sectionStations[i];const auto&b=p.sectionStations[i+1];double ds=b.arcLength-a.arcLength,dw=b.width-a.width,dh=b.height-a.height;v+=ds*(a.width*a.height+(a.width*dh+a.height*dw)/2+dw*dh/3);}return v;
}
std::vector<StlSweepStation> BuildRectangularCBendDiffuserStations(const RectangularCBendDiffuserParameters&p){ValidateRectangularCBendDiffuserParameters(p);return Sample(p);}
StlSurfaceSweepResult BuildRectangularCBendDiffuserSurface(const RectangularCBendDiffuserParameters&p){
 ValidateRectangularCBendDiffuserParameters(p);StlSurfaceSweepOptions o;o.capStart=true;o.capEnd=true;o.sideRegion="wall";o.startRegion="inflow";o.endRegion="outflow";return BuildStlSweptSurface(BuildRectangularCBendDiffuserStations(p),o);
}
}
