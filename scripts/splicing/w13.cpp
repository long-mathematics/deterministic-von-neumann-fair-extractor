// Integer interval proof. Compile with g++ -std=c++17 -O3 -ftrapv. Keep assertions enabled.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <iostream>
#include <vector>
#include <utility>
using namespace std;
using I=long long;
using Z=__int128_t;
const I P=1000000000000LL, EPS=P/10000000, B0=3773*P/10000, B1=3777*P/10000;
I narrow(Z x){assert(-9000000*P<x && x<9000000*P);return I(x);}
I lo(Z n,I d=P){assert(d>0);return narrow(n<0?(n-d+1)/d:n/d);}
I hi(Z n,I d=P){return -lo(-n,d);}
I down(I a,I b){return lo(Z(a)*b);}
I up(I a,I b){return hi(Z(a)*b);}
I divu(I a,I b){return hi(Z(a)*P,b);}
I divl(I a,I b){return lo(Z(a)*P,b);}
I root(I v){assert(v>=0);I r=sqrtl((long double)v*P); // seed only
 while(Z(r)*r>Z(v)*P)--r;
 while(Z(r+1)*(r+1)<=Z(v)*P)++r;
 return r;}
I sq(I a){return up(a,a);}
I power(I x,int n) {I y=P; assert(x>=0 && n>=0);
 for(;n;n>>=1){if(n&1)y=up(x,y); if(n>1)x=sq(x);}return y;}
I ex(I x){ // upper bound for P exp(-x/P)
 assert(x>=0); x=min(x,50*P);
 I a=divu(P,P+(x>>18));for(int i=0;i<18;i++)a=sq(a);
 return a;}
struct R{
 I l,h;
 R(I a,I b):l(a),h(b){assert(a<=b);}
 R(I a=0):l(a),h(a){}
 I absmax() const {return max(-l,h);}
};
R operator+(R a,R b){return {a.l+b.l,a.h+b.h};}
R operator-(R a,R b){return {a.l-b.h,a.h-b.l};}
R operator*(R a,R b){
 if(a.l>=0 && b.l>=0)return {down(a.l,b.l),up(a.h,b.h)};
 Z v[]={Z(a.l)*b.l,Z(a.h)*b.l,Z(a.l)*b.h,Z(a.h)*b.h};
 return {lo(*min_element(v,v+4)),hi(*max_element(v,v+4))};}
R operator/(R a,R b){assert(b.l>0);return {divl(a.l,a.l<0?b.l:b.h),divu(a.h,a.h<0?b.h:b.l)};}
R sqrtR(R a){return {root(a.l),root(a.h)+1};}
R powR(R x,I n){ // n/P >= 0, 26 binary places and one enclosing factor
 assert(x.l>0 && n>=0);
 R out(P);while(n>=P){out=out*x;n-=P;}
 for(int i=0;i<26 && n;i++){
    x=sqrtR(x); n*=2;if(n>=P){out=out*x;n-=P;}
 }
 return n?out*R(min(P,x.l),max(P,x.h)):out;}
R cosine(I x){ // through degree 26 with upper correction at 28
 R v=P,s=P;for(int i=1;i<=14;i++){
   v=v*R(x)*R(x)/R((2*i)*(2*i-1)*P);
   if(i<14)s=(i%2?s-v:s+v);else s.h+=v.h;
 }return s;}
I radius(I cosx,I b,bool upper){
 I l=70*P/100,h=84*P/100;
 auto test=[&](I r){
    R y=sqrtR(P+R(r)*(R(r)-R(2*cosx)));
    R H=R(r)*powR(R(r)+y,b);
    return upper?H.l>P:H.h>=P;
 };
 assert(!test(l)&&test(h));
 while(h-l>1){I t=(l+h)/2;if(test(t))h=t;else l=t;}
 return upper?h:l;}
struct Box{
 R a,r,y,X,Y2;
 I mu,boost;
 Box(I start,I len){
    R c(start+len>3141592*P/1000000?-P:cosine(start+len).l,cosine(start).h);
    r=R(radius(c.l,B1,false),radius(c.h,B0,true));
    X=r*c; y=sqrtR(P+r*r-R(2*P)*X);
    Y2=r*r*(P-c*c); Y2.l=max(0LL,Y2.l);
    R S=r+y;
    boost=(P-R(4*P/5)*(X-X*X+Y2)+R(4*P/25)*r*r*y*y).h;assert(boost>0);
    a=r/S;a.l=min(a.l,P/2);a.h=min(a.h,P/2);assert(a.l>29*P/100 && a.l<=a.h);
    R b(B0,B1), z=b*r/(S*(y+b*r));
    R f=P-R(2*P)*z*c;
    R d=r*f/sqrtR(f+z*z);
    R nu=R(2*P)*d/(r*r*(P+d));
    R slope=b*r*sqrtR(Y2/(r*r))/(y*S*(P+b*r*(P+(r-c)/y)/S));
    R ds=r*sqrtR(P+slope*slope);
    mu=(ds/(nu*R(314159*P/100000))).h;
 }
};
I risk(I v,I h){
 h=down(h,99999*P/100000);
 if(v==0||Z(h)*h>=Z(80*P)*v)return 2*ex(40*P);
 return 2*ex(lo(Z(h)*h,2*v));}
const int N=8;
const I data0[][N]={
{0},
{-4878,418163,-8594143,77426928,-343273478,1005769202,-1290152677,1044863479},
{48156,-5199645,101861401,-829824558,4060225834,-9453484112,9853167137,-869939488},
{-272042,6014755,-325772397,2059667329,-8926040571,8308372444,8716141360,-32905907550},
{-2391766,-5436981,24196238,3179129753,-16902532997,85521740679,-135756721741,105284292345},
{12514790,314001160,1898021035,-15043286551,-7313877584,-9349396316,77109306917,-44486310435},
{13035346,-148754405,-3342364189,-8174213997,55836750122,-4347105959,-40814467510,9959980724},
{-17319920,-249859640,182117302,16970141794,-15366256253,-44620592976,29384434474,-9491885095},
{-705784,185453132,1561298213,-2254908276,-35316494890,78033468594,-55614570774,27208813623},
{5762056,26426940,-435728353,-4398972468,19428841063,-17976796317,13021380733,-416985287},
{-1062221,-35864111,-156012503,1643960224,-2305694220,-1246586330,968904812,-2090041971},
{-385829,2151747,68122179,-105029030,-630105684,840215420,-1317560198,125910323},
{78845,1350300,-2849321,-26917908,144347460,-73304867,187296515,41490987},
{1444,-85533,-476215,2991511,-3347974,4680480,3129336,3159198},
};
struct C{
 R x,y;
 C(R x=R(),R y=R()):x(x),y(y){}
 C bar()const{return C(x,R()-y);}
 I norm()const{return sq(x.absmax())+sq(y.absmax());}
};
C operator+(C a,C b){return {a.x+b.x,a.y+b.y};}
C operator-(C a,C b){return {a.x-b.x,a.y-b.y};}
C operator*(C a,C b){return {a.x*b.x-a.y*b.y,a.x*b.y+a.y*b.x};}
C operator/(C a,R b){return {a.x/b,a.y/b};}
C cpowI(C a,int n){
 C c=R(P);
 for(;n;n>>=1){if(n&1)c=c*a;if(n>1)a=a*a;}
 return c;
}
R powi(R a,int n){R c=P;for(;n;n>>=1){if(n&1)c=c*a;if(n>1)a=a*a;}return c;}
I choose(int n,int j){I c=1;for(int i=1;i<=j;i++)c=c*(n-i+1)/i;return c;}
const int M=13;
int alpha[]={0,0,0,3,34,400,750,930,1000,1000,1000,1000,1000,1000};
I threshold(int j){
 const I J[]={1,8,36,120,330,792,1716,3432};
 if(j>=8)return P;
 I v=0;
 for(int i=0;i<=j;i++)v+=J[i]*choose(17+j+i,j-i)*((j-i)%2?-1:1);
 return P-hi(Z(P)*abs(v)*(1000-alpha[j]),1000*choose(M,j));
}
vector<R> masses(I a){
 vector<R> p(M+1);p[0]=P;
 for(int k=1;k<=M;k++){
    for(int j=k;j>0;j--)p[j]=p[j]*(P-a)+p[j-1]*a;
    p[0]=p[0]*(P-a);
 }
 R S=0;
 for(auto&v:p){v=v*v;S=S+v;}
 R pre=0;
 for(auto&v:p){R t=pre/S;pre=pre+v;v=t;}
 return p;
}
int main(){
 #ifdef NDEBUG
 #error "Enable assertions"
 #endif
 I V[M+1]={};
 const I dx=P/2000,first=921*P/1000;
 assert(cosine(first).l>divu(P,powR(2*P,divl(P,P+B1)).l));
 for(I x=first;x<3141593*P/1000000;x+=dx){
   Box b(x,dx);
   C w(b.X,sqrtR(b.Y2)),Q=C(P)-w,s=w*Q;
   C W=w.bar()/b.r,U=Q.bar()/b.y;
   C ss=s-C(684*P/1000), form=(C(P)-w-w)*cpowI(s.bar()/(b.r*b.y),32)/powi(b.r*b.y,32);
   vector<R> lo0=masses(b.a.l),hi0=masses(b.a.h),lo1=masses(P-b.a.h),hi1=masses(P-b.a.l);
   for(int j=1;j<=M;j++){
      R a=alpha[j]*(P/1000);
      auto side=[&](bool rev){
         R r=rev?b.y:b.r,y=rev?b.r:b.y;
         C A=rev?U:W,B=rev?W:U;
         R D=rev?R(hi1[j].l,lo1[j].h):R(hi0[j].l,lo0[j].h);
         R v=(a-D)/(choose(M,j)*P);
         for(int i=0;i<15-j;i++)v=v/y;
         for(int i=0;i<33+j;i++)v=v/r;
         return C(v)*cpowI(A,33+j)*cpowI(B,15-j);
      };
      C proj;
      for(int i=N-1;i>=0;i--)proj=proj*ss+C(data0[j][i]);
      C Z=side(false)-side(true)-form*proj;
      V[j]+=up(b.mu,Z.norm());
   }
 }
 I total=0;
 for(int j=1;j<=M;j++){
    I h=threshold(j);assert(h>0);
    I v=up(V[j],dx),c=risk(v,h);
    total+=c;
    cout<<j<<" "<<v<<" "<<h<<" "<<c<<endl;
 }
 cout<<"cost "<<total<<"/"<<P<<endl;
 assert(total<4*P/1000);
}
