"""Postprocess the continuous operator bounds. Run with Sage Python."""
from sage.all import RealIntervalField, QQ
import sys, re
R=RealIntervalField(256)
E=R(-1,1)
pi=R.pi()
def number(name):
    pattern=r'^'+name+r' \[([^ ]+) \+/- ([^\]]+)\]$'
    m=re.findall(pattern,raw,re.M)
    assert len(m)==1
    return R(m[0][0])+E*R(m[0][1])
raw=open(sys.argv[1]).read()
n=number('norm2')+E*R('1e-20')
v=number('quadratic')+E*R('1e-17')
gap=(number('HS2')+R('1e-9')).sqrt()
eps=((number('residual2')+R('5e-29')).sqrt()+R('1e-18'))/(2*n).sqrt()
f=number('overlap')+E*R('1e-16')
F=number('F0')+E*R('1e-16')
rho=v/n
assert gap<R('.0035') and rho>R('.00494') and F>0
sep=rho-gap/2
eta=rho+R(0,1)*eps**2/sep
lam=1-eta
angle=eps/sep
dist=angle*(1+angle**2)
assert R('1.142')*F<R('.158')**2
a=R(2).sqrt()*f/n.sqrt()
share=(a+E*dist*R('.158'))**2/(F*lam)
for name,value in [('HS bound',gap),('unit residual',eps),('norm distance',dist),('lambda',lam),('overlap',a),('fraction',share),('contribution',share*F)]:
    print(name,value.str(style='brackets'))
assert dist<R('1e-6')
C=R('1.3775246297516415785858472570018700196221')+R(0,1)*R('1e-40')
M=1/(C*(R(2)**(2/C)-1).sqrt())
assert abs(M-R('.55102397981692723002301641417230578227'))<R('1e-37')
beta=M.arctan()
def eq(x):
    return (beta*x).sin()-eta.sqrt()*(pi*x/2).cos()
def bound(s):
    lo,hi=QQ(0),QQ(1)
    for i in range(115):
        mid=(lo+hi)/2
        q=eq(R(mid))
        if (q<0 if s==0 else not q>0):lo=mid
        else:hi=mid
    return lo if s==0 else hi
l,r=bound(0),bound(1)
assert eq(R(l))<0 and eq(R(r))>0
nu=R(l,r)
print('nu',nu.str(style='brackets'))
X=R(-80)
val=R(0)
for row in open('trial.tsv'):
    t,b=map(R,row.split())
    def primitive(x):
        return (2*(x-t).sinh()/R(3).sqrt()).arctan()
    val+=b*(primitive(X)-primitive(X-1))
amp=(val/n.sqrt()+E*(dist+R('2e14')*(X*3/4).exp()))*nu*(-X*nu).exp()/(1-(-nu).exp())
print('tip amplitude',amp.str(style='brackets'))
def within(x,lo,hi):
    assert R(lo)<x and x<R(hi)
within(lam,'0.99505904741461515','0.99505904741461518')
within(share,'0.797098579245','0.797098579252')
within(share*F,'.0171699863048','.0171699863050')
within(nu,'0.1364830561436252','0.1364830561436256')
within(amp,'.2953500','.2953505')
assert dist<R('1.58e-12') and eps<R('5.1e-15')
within(F,'.0215406058320911','.0215406058320916')
assert a-dist*R('.158')>0
cancel=(share*F/lam).sqrt()*amp
within(cancel,'.03879694','.03879702')
print('cancellation magnitude',cancel.str(style='brackets'))
print("Verified isolated-mode enclosures")
