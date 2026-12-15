// Enclose primitive residual, gap and coupling on the two Gauss meshes.
#include <flint/arb.h>
#include <cstdlib>
#define require(ok) do { if(!(ok)){fprintf(stderr,"Verification failed on line %d: %s\n",__LINE__,#ok);std::exit(1);} } while(0)
#include <vector>
#include <fstream>
#include <iostream>
#include <string>
#include <cmath>
#include <array>
#include <omp.h>
using namespace std;
constexpr int prec=122;
struct B {
    arb_t x;
    B(){arb_init(x);}
    B(int i):B(){arb_set_si(x,i);}
    B(const B& a):B(){arb_set(x,a.x);}
    B& operator=(const B& a){arb_set(x,a.x);return *this;}
    ~B(){arb_clear(x);}
    void show(const char* s) const {printf("%s ",s); arb_printn(x,26,0); puts("");}
    B& operator+=(const B& a){arb_add(x,x,a.x,prec);return *this;}
    void err(const B& a){arb_add_error(x,a.x);}
};
#define OP(op,fn) inline B operator op(const B&a,const B&b){ B r; arb_##fn(r.x,a.x,b.x,prec);return r;}
OP(+,add) OP(-,sub) OP(*,mul) OP(/,div)
B sq(const B&a){B r;arb_sqr(r.x,a.x,prec);return r;}
B exp(const B&a){B r;arb_exp(r.x,a.x,prec);return r;}
B log(const B&a){B r;arb_log(r.x,a.x,prec);return r;}
B root(const B&a){B r;arb_sqrt(r.x,a.x,prec);return r;}
B ab(const B&a){B r;arb_abs(r.x,a.x);return r;}
bool lt(const B&a,const B&b){return arb_lt(a.x,b.x);}
B dec(const string& s){B a; int bad=arb_set_str(a.x,s.c_str(),prec);require(!bad);return a;}
B pi,eta,aa,half,quarter,r3;
struct Node {
    B x,w,v,c,s,t,p,d,e,h,d2,e2; // exp x, cos and sin half angle, sin angle, slope, sinh and cosh half height
    B u,pu,du,q,L[3],hv,eg,ww;
    double y;
};
struct Term {B a,b;};
vector<Term> trial;
struct Rank { B a,l[3];};
vector<Rank> ranks;
void load(){
    ifstream f("trial.tsv"),g("rank.tsv");
    string s,w;
    B sum;
    while(f>>s>>w){
        B t=dec(s),b=dec(w);
        require(lt(-234,t)&&lt(t,43));
        trial.push_back({exp(t),b});sum+=ab(b);
    }
    require(trial.size()==2216&&lt(sum,1));sum.show("trial L1");
    sum=0;
    while(g>>s){
        Rank a; B t=dec(s);
        require(lt(-11,t)&&lt(t,7));
        a.a=exp(t);
        for(B &l:a.l){g>>w;l=dec(w);sum+=ab(l);}
        ranks.push_back(a);
    }
    require(ranks.size()==43&&lt(sum,1));sum.show("rank L1");
}
void evaluate(Node& n,bool outer){
    n.q=1/(1+exp((5*n.x+6)/3));
    for(auto &r:ranks){
        B a=sq(n.v/r.a);
        B t=2/(a+1/a);
        for(int k=0;k<3;k++)n.L[k]+=t*r.l[k];
    }
    for(auto &r:trial){
        B a=n.v/r.a,b=1/a,ch=(a+b)*half;
        B z=sq(ch),t=1/(z-quarter),f=r.b*t;
        n.u+=f*ch;
        if(outer){
            n.pu+=f*t*(z*half+quarter);
            n.du+=f*t*(b-a)*(z+quarter);
        }
    }
    n.u=n.u*r3;
    n.pu=n.pu*pi;
    n.du=n.du*r3*half;
    n.ww=n.w*n.t/(2*pi);
}
vector<Node> mesh(int count){
    ifstream in("mesh"+to_string(count));
    vector<Node> a(count*468);
    B rel=dec("1e-40"),tiny=dec("1e-180"),mass;
    string s;
    for(auto &p:a){
        for(B* entry:{&p.x,&p.w,&p.v,&p.c,&p.s,&p.t,&p.p,&p.d,&p.e,&p.h,&p.d2,&p.e2}){
            in>>s;require(in);*entry=dec(s);
            entry->err(ab(*entry)*rel+tiny);
        }
        p.y=arf_get_d(arb_midref(p.x.x),ARF_RND_NEAR);
        B y;arb_set_d(y.x,p.y);require(lt(ab(p.x-y),dec("1e-10")));
        // Vary C across the published width 1e-40, using |dh/dC|<2 and |dp/dC|<4.
        p.h.err(2*rel); p.p.err(4*rel);
        B left=(p.y<0?2*p.v:B(4))*4*rel;
        p.d.err(left);p.e.err(left);
        B right=(p.y>0?2/p.v:B(4))*4*rel+dec("1e-98");
        p.d2.err(right);p.e2.err(right);
        mass+=p.w;
    }
    require(!(in>>s)&&lt(ab(mass-422),dec("1e-25")));
    #pragma omp parallel for schedule(dynamic,10)
    for(int i=0;i<(int)a.size();i++)evaluate(a[i],count==60);
    return a;
}
// H=partial_X partial_Y E, E=sum of the two B kernels
void pair_integrals(const Node& a,const Node& b,B& H,B& E,bool deriv,bool value){
    bool right=a.y>0 && b.y>0;
    const B &d=right?a.d2:a.d, &e=right?a.e2:a.e;
    const B &D=right?b.d2:b.d, &F=right?b.e2:b.e;
    B w=d*F-e*D,W=sq(w);
    B z=w*(e*F-d*D);
    B d1=a.s*b.c,d2=a.c*b.s;
    B l=1;
    for(int sig:{1,-1}){
        B s=sig==1? d1-d2:d1+d2;
        B S=sq(s), v=W+S;
        if(value)l=l*(v/S);
        if(deriv){
            B t=s*(sig==1?a.c*b.c+a.s*b.s:a.c*b.c-a.s*b.s);
            B vt=z*a.p+t, vu=z*b.p+sig*t;
            B h=a.p*b.p*(1+2*W)+sig*(1-2*S);
            H+=((2*vt*vu/v-h)/v-sig/S);
        }
    }
    if(value)E=half*log(l);
    if(deriv)H=H*quarter*a.t*b.t;
}
B corner(const Node&a,const Node&b){
    B f=4*a.v*b.v/sq(a.v+b.v),u=aa*f;
    return quarter*u*(2-3*f+u*f)/sq(1-u);
}
void row(Node& a,const vector<Node>& inner){
    B ans,eu,err;
    for(auto& b:inner){
        bool near=fabs(a.y-b.y)<76;
        bool val=fabs(b.y)<55;
        B H,E;
        if(near||val)pair_integrals(a,b,H,E,near,val);
        if(val)eu+=b.ww*E;
        require(arb_is_finite(H.x)&&arb_is_finite(E.x));
        if(near)ans+=b.w*b.u*H;
        if(near){
            B rem=H-a.q*b.q*corner(a,b)-a.L[0]*b.L[0]+a.L[1]*b.L[1]+a.L[2]*b.L[2];
            err+=b.w*sq(rem);
        }
    }
    require(arb_is_finite(ans.x));
    a.hv=ans;
    a.eg=err;
    a.ww=eu;
}
int main(){
    setbuf(stdout,nullptr);
    double start=omp_get_wtime();
    arb_const_pi(pi.x,prec);half=dec("0.5");quarter=sq(half);r3=root(3)*half;
    eta=dec("0.0049409525853845");
    B slope=dec("0.55102397981692723002301641417230578227");
    slope.err(dec("1e-37"));aa=sq(slope)/(1+sq(slope));
    load();
    auto a=mesh(60),b=mesh(36);
    fprintf(stderr,"mesh %.1fs\n",omp_get_wtime()-start);
    int done=0;
    #pragma omp parallel for schedule(dynamic,4)
    for(int i=0;i<(int)a.size();i++){
        row(a[i],b);
        int k;
        #pragma omp atomic capture
        k=++done;
        if(k%4000==0)fprintf(stderr,"%d rows %.1fs\n",k,omp_get_wtime()-start);
    }
    B n,v,e,gap,over,F;
    for(auto& z:a){
        n+=z.w*z.u*z.pu;
        v+=z.w*z.u*z.hv;
        e+=z.w*sq(z.hv-eta*z.pu);
        gap+=z.w*z.eg;
        over+=z.w*z.du*(z.ww-z.h*half);
        F+=z.w*z.t/pi*(z.h-z.ww);
    }
    for(auto* x:{&n,&v,&e,&gap,&over,&F})require(arb_is_finite(x->x));
    n.show("norm2");v.show("quadratic");e.show("residual2");gap.show("HS2");
    over.show("overlap");F.show("F0");(1-v/n).show("Rayleigh");(2*sq(over)/(F*(n-v))).show("share");
    fprintf(stderr,"total %.1fs\n",omp_get_wtime()-start);
}
