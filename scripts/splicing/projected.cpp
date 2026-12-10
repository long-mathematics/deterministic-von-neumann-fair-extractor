#include <fstream>
#define PROJECTION
#include "positive.cpp"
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
R ipow(R a,int n){R c=P;for(;n;n>>=1){if(n&1)c=c*a;if(n>1)a=a*a;}return c;}
vector<C> phases(C u){
 // Unit complex number. The box midpoint lies in radius 1+err.
 // Normalize its length with an outward interval, then use |u^m-v^m|<=m |u-v|.
 C mid((u.x.l+u.x.h)/2,(u.y.l+u.y.h)/2);
 C v=mid/sqrtR(mid.x*mid.x+mid.y*mid.y);
 I err=root((v-u).norm())+1;
 vector<C> a(50);
 C g(P);
 for(int i=0;i<50;i++){
    R e(-i*err,i*err);
    a[i]=g+C(e,e);g=g*v;
    // restart powers by squaring to keep intervals small
    if(i>0 && (i+1)%2==0){
      int n=i+1; C z=v;g=C(P);
      while(n){if(n&1)g=g*z;n>>=1;if(n)z=z*z;}
    }
 }
 return a;
}
I dataZ[57][26][13],VZ[57][26];
R massSum(const vector<R>&p){R s=0;for(auto v:p)s=s+v*v;return s;}
int main(){
 ifstream file("projection.dat");
 for(int L=33;L<=56;L++)for(int j=0;j<=8*L/19;j++){
   int n,t;file>>n>>t;assert(file&&n==L&&t==j);
   for(I&x:dataZ[L][j]){file>>x;assert(file&&abs(x)<1000*P);}
 }
 I dx=P/2000;
 for(const Box&b:mesh(dx)){
   C w(b.X,sqrtR(b.Y2)),Q=C(P)-w,s=w*Q;
   C ss=s-C(684*P/1000), form=C(P)-w-w;
   R ry=b.r*b.y;
   auto W=phases(w/b.r),T=phases(Q/b.y);
   R ratio=b.a/(P-b.a);

   vector<R> pk(1,P);
   R jm=P;
   for(int k=1;k<=23;k++){
     pk.push_back(0);
     for(int j=k;j>0;j--)pk[j]=pk[j]*(P-b.a)+pk[j-1]*b.a;
     pk[0]=pk[0]*(P-b.a);
     R J=massSum(pk);
     if(k>=13)for(int L=33;L<=56;L++)if(8*L/19==k){
       int d=k-8*(L-1)/19;
       R fac(powR(b.a.l,divu(k*P-B0*L,P+B0)).l,powR(b.a.h,divl(k*P-B1*L,P+B1)).h);
       R eta=ipow(ratio,L);
       for(int j=0;j<=k;j++){
         auto side=[&](bool rev){
            C F=rev?Q:w,H=rev?w:Q;
            R y=rev?b.r:b.y, a=rev?P-b.a:b.a;
            auto&A=rev?T:W;auto&B=rev?W:T;
            int deg=39-L-j;
            C ph=(deg>=0?A[deg]:A[-deg].bar())*B[39-k+j];
            R prob=pk[rev?k-j:j];
            R weight=fac*(rev?eta:R(P))*prob/(d?jm:J);
            if(!d)return ph*C(weight);
            R t(lo(P*j,k),hi(P*j,k));
            auto theta=[&](R u){return a*a*(R(2*P)-a-u)/(a+(P-R(2*P)*a)*u);};
            R al(theta(t).l,theta(R(lo(P*(j-1),k),hi(P*(j-1),k))).h);
            R U=(P-t)/(P-a),Z=t/a;
            C G=H*C(U*U)+(C(al)-F*F)*C(Z*Z)*H.bar()/(y*y);
            return ph*C(weight)*G;
         };
         C poly;
         for(int i=12;i>=0;i--)poly=poly*ss+C(dataZ[L][j][i]);
         C adj=(form*poly)/ipow(ry,39);
         C val=side(false)-side(true)-adj;
         VZ[L][j]+=up(b.mu,val.norm());
       }
     }
     jm=J;
   }
 }
 I cost=0;
 for(int L=33;L<=56;L++){
    int k=8*L/19,d=k-8*(L-1)/19;
    I sub=0;
    for(int j=0;j<=k;j++)sub+=risk(up(VZ[L][j],dx),room(k,j,d)-P/100000);
    cout<<L<<" "<<sub<<endl;cost+=sub;
 }
 cout<<"cost "<<cost<<" / "<<P<<endl;
 assert(cost<15*P/100);
}
