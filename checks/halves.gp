\\ Formal rational functions in d, a, and w modulo w^2=d(d+a^2)(d+16).
\\ gp -q -f halves.gp
F=d*(d+a^2)*(d+16);
mul(f,g)=[f[1]*g[1]+f[2]*g[2]*F,f[1]*g[2]+f[2]*g[1]];
inv(f)=[f[1],-f[2]]/(f[1]^2-f[2]^2*F);
divi(f,g)=mul(f,inv(g));
ck(t,s)={if(!t,error(s));print("PASS ",s)};
{
 my(one=[1,0],V=[0,1],s=d/(4*a),x=[(a+4)*d,-1]/(2*(4*a-d)),y=[(a+4)*d,1]/(2*(4*a-d)),m=[(a-4)*d,-1]/(2*(4*a+d)),n=[(a-4)*d,1]/(2*(4*a+d)));
 my(p=divi(m,y),q=divi(x,m),r=a*V/(d*(d+a^2)),z=4*V/(d*(d+16)));
 my(u=d*(d+16)/(4*(d+a^2)),v=(1-a^2*(a^2-16)/(d+a^2)^2)*V/8,uc=4*d*(d+a^2)/(a^2*(d+16)),vc=8/a^3*(1-16*(16-a^2)/(d+16)^2)*V);
 my(xa=(a*u*one-v)/(2*(4-u)),ya=(a*u*one+v)/(2*(4-u)),xc=(16/a*uc*one-vc)/(2*(4-uc)),yc=(16/a*uc*one+vc)/(2*(4-uc)));
 ck(mul(r,r)==(a*s+4)/(s*(4*s+a))*one && mul(r,z)==one/s,"R^2 and RZ");
 ck(one+s*mul(r,r)==(a+4)*(1+s)/(4*s+a)*one,"L");
 ck(divi((1+s)*(one+r),mul(z,((a/4)*(d/16+1)*one+V/64)/(d/16+a/4)))==((d/16+a/4)^2/((a/4)*(d/16+(a/4)^2)))*one,"torsion correction");
 ck(mul(v,v)==u*(u^2+(a^2-8)*u+16)*one,"p_a");
 ck(mul(vc,vc)==uc*(uc^2+((16/a)^2-8)*uc+16)*one,"p_c");
 ck(mul(x,y)==-d/4*one && mul(m,n)==-d/4*one,"both products");
 ck(mul(p,q)==divi(x,y) && divi(p,q)==divi(m,n),"pq and p/q");
 ck(p==divi(one-r,one+r),"p Moebius");
 ck(q==-divi(one-z,one+z),"q Moebius");
 ck(xa==-mul(mul(p,p),ya) && mul(p,ya)==-s*r,"x_a and y_a");
 ck(xc==-mul(mul(q,q),yc) && mul(q,yc)==s*z,"x_c and y_c");
}
quit
