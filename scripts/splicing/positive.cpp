#ifdef NDEBUG
#error "Enable assertions"
#endif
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
    mu=(ds/(nu*r*r*y*y*R(314159*P/100000))).h;
 }
};
// k=m+1. The normalized squared kernel factor after division by (pi_k/J_m)^2.
I factor(const Box &w,R t,bool rev,int k){
 R x=rev?P-w.X:w.X, r=rev?w.y:w.r, y=rev?w.r:w.y, a=rev?P-w.a:w.a;
 R s=(P-t)/(P-a), v=t/a; s=s*s; v=v*v;
 R real=(y*y-R(2*P)*w.Y2)*s-(r*r-R(2*P)*w.Y2)*v;
 R imag=(P-x)*s+x*v;
 auto theta=[&](R u){return a*a*(R(2*P)-a-u)/(a+(P-R(2*P)*a)*u);};
 R alphaL=theta(t),alphaH=theta(R(max(0LL,t.l-hi(P,k)),max(0LL,t.h-lo(P,k))));
 R z=real+R(alphaL.l,alphaH.h)*v;
 return divu(sq(z.absmax())+up(4*w.Y2.h,sq(imag.absmax())),down(y.l,y.l));
}
// Binomial mass endpoints and exact enclosure of maximum at j/k if interior.
vector<R> binomial(int k,R a){
 vector<R> p(k+1,P);
 for(int h=1;h<=k;h++){
    p[h]=p[h-1]*a;
    for(int j=h-1;j>0;j--)p[j]=p[j]*(P-a)+p[j-1]*a;
    p[0]=p[0]*(P-a);
 }return p;}
I room(int k,int j,int d){
 if(j==0||j==k)return P;
 if(j==1||j==k-1)return P-divu((1+d)*P,k*P);
 int l=min(j,k-j); I b=1;
 for(int u=1;u<=l && b<100000000;u++)b=b*(k+1-u)/u;
 return P-hi(Z(1+2*d)*P,b);
}
I risk(I v,I h){
 h=down(h,99999*P/100000);
 if(v==0||Z(h)*h>=Z(80*P)*v)return 2*ex(40*P);
 return 2*ex(lo(Z(h)*h,2*v));}
struct Case{int L,k,d;I expo;vector<I> V;};
vector<Box> mesh(I dx){
 const I first=921*P/1000;
 assert(cosine(first).l>divu(P,powR(2*P,divl(P,P+B1)).l)); // seam cosine upper
 vector<Box> boxes;
 for(I x=first;x<3141593*P/1000000;x+=dx)boxes.emplace_back(x,dx);
 return boxes;}


I finite(I D,int K,I dx,int start=5){
 vector<Case> cs;
 I delta=D-P;
 if(start==57){
   assert(delta==7*P/2);
   for(int L=57;L<=80;L++){
     int k=8*L/19, d=k-8*(L-1)/19;
     cs.push_back({L,k,d,divl(2*(k*P-B1*L),P+B1),vector<I>(k+1)});
   }
   assert(80*B0+delta-EPS>=33*P && 80*B1+delta<34*P);
   assert(81*(8*P-19*B1)>=19*delta);
   start=81;
 }
 for(int L=start; L*B0+delta-EPS<K*P; L++)
 for(int k=(L*B0+delta-EPS)/P; k<=min(I(K)-1,(L*B1+delta)/P);k++)
 for(int d=0;d<=1;d++){
    if((L-1)*B1+delta<(k-d)*P || (L-1)*B0+delta-EPS>=(k-d+1)*P)continue;
    I h=max(k*P-B1*L,delta-EPS-(d?B1:P));
    cs.push_back({L,k,d,divl(2*h,P+B1),vector<I>(k+1)});
 }
 vector<vector<I>> peak(K);
 for(int k=4;k<K;k++)for(int j=0;j<=k;j++)
     peak[k].push_back(binomial(k,R(lo(P*j,k),hi(P*j,k)))[j].h);
 for(auto &w:mesh(dx)){
   vector<R> left(K+1),right(K+1);left[0]=right[0]=P;
   I Jold=P;
   auto step=[](vector<R> &v,int k,I a){
      for(int j=k;j>0;j--)v[j]=v[j]*(P-a)+v[j-1]*a;
      v[0]=v[0]*(P-a);
   };
   for(int k=1;k<K;k++){
     step(left,k,w.a.l);step(right,k,w.a.h);
     I J=0;
     for(int j=0;j<=k;j++)J+=down(right[j].l,right[j].l); // J decreases up to a=1/2
     if(k>=4){
       vector<I> A(k+1),B(k+1),C(k+1),E(k+1);
       for(int j=0;j<=k;j++){
         R t(lo(P*j,k),hi(P*j,k));
         I p=w.a.h<t.l?right[j].h:w.a.l>t.h?left[j].h:peak[k][j];
         A[j]=sq(divu(p,J));B[k-j]=A[j];
         I v=sq(divu(p,Jold));
         C[j]=up(v,factor(w,t,false,k));
         E[k-j]=up(v,factor(w,P-t,true,k));
       }
       for(auto &c:cs)if(c.k==k){
          I eta=power(divu(w.a.h,P-w.a.h),c.L);
          I weight=up(up(D<4*P?up(w.mu,w.boost):w.mu,powR(w.a.h,c.expo).h),P+eta);
          for(int j=0;j<=k;j++)
            c.V[j]+=up(weight,(c.d?C:A)[j]+up(eta,(c.d?E:B)[j]));
       }
     }
     Jold=J;
   }
 }
 I total=0;
 for(auto &c:cs){
   I u=0;
   for(int j=0;j<=c.k;j++)u+=risk(up(c.V[j],dx),room(c.k,j,c.d));
   total+=u;
   if(u>P/1000)cout<<"L "<<c.L<<" k "<<c.k<<" d "<<c.d<<" cost "<<u<<endl;
 }
 cout<<"finite cost "<<total<<" parts in "<<P<<endl;return total;
}


// Uniform bounds in a rectangle K<=k<H, t=j/k in a bin.
I gauss(R a,R t,int K){
 I gap=max(0LL,max(a.l-t.h,t.l-a.h));
 I arg=4*K*down(gap,gap);
 I v=up(a.h,P-a.l);
 I c;
 if(t.l>=P/10 && t.h<=9*P/10){
    c=divu(up(2*v,P+hi(P,K)),down(t.l,P-t.h));
 }else{
    assert(arg>=P);
    c=up(13*v,(K+1)*P);
 }
 return up(c,ex(arg));
}
I blocks(I D,int K0,int end,I dx,int n){
 I sum=0;
 vector<Box> grid=mesh(dx);
 for(int K=K0;K<end;){
    int H=min(end,K*2);
    I exponent[]={divl(2*(D-EPS-2*P),P+B1),divl(2*(D-EPS-P-B1),P+B1)};
    int L=(K*P-7*P/2)/B1; // valid for both schedules
    vector<I> V[2]={vector<I>(n),vector<I>(n)};
    for(auto &w:grid){
       I eta=power(divu(w.a.h,P-w.a.h),L);
       I weight[2];
       for(int d=0;d<=1;d++)
         weight[d]=up(up(up(w.mu,w.boost),powR(w.a.h,exponent[d]).h),P+eta);
       for(int i=0;i<n;i++){
          R t(lo(P*i,n),hi(P*(i+1),n));
          I A=gauss(w.a,t,K), B=gauss(P-w.a,t,K);
          V[0][i]+=up(weight[0],A+up(eta,B));
          auto gain=[&](I v,bool rev){
              I M=factor(w,t,rev,K);return up(v,M);};
          V[1][i]+=up(weight[1],gain(A,false)+up(eta,gain(B,true)));
       }
    }
    I subtotal=0;
    for(int d=0;d<=1;d++){
       vector<I> costs;I worst=0;
       for(auto v:V[d]){
          I val=up(v,dx);worst=max(worst,val);
          costs.push_back(risk(val,P-hi((1+d)*P,K)));
       }
       for(int k=K;k<H;k++)for(int i=0;i<n;i++){
           int count=((i+1)*k+n-1)/n-(i*k+n-1)/n+(i==n-1);
           subtotal+=(d?1:2)*count*costs[i];}
       cout<<"block ["<<K<<","<<H<<") d="<<d<<" max variance "<<worst<<endl;
    }
    cout<<"cost "<<subtotal<<endl;
    sum+=subtotal;K=H;
 }
 cout<<"block cost "<<sum<<" parts in "<<P<<endl;return sum;
}

#ifndef PROJECTION
int main(){
 assert(finite(7*P/2,100,P/500)<290*P/1000);
 assert(finite(9*P/2,100,P/500,57)<10*P/1000);
 assert(blocks(7*P/2,100,5000,P/500,1000)<10*P/1000);
 cout<<"All positive-row bounds through degree 4999 passed."<<endl;
}
#endif
