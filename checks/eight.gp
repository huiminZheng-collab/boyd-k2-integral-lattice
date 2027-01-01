\\ gp -q -f eight.gp
ck(test,desc)={if(!test,error(desc));print("PASS ",desc)};
pt(E,W,T,i,n)=elladd(E,ellmul(E,W,i%n),ellmul(E,T,i\n));
ad(i,h,n)=(i+h)%n+n*((i\n+h\n)%2);
pairing(f,g,h,n)=sum(i=0,2*n-1,f[i+1]*g[1+ad(i,h,n)]-g[i+1]*f[1+ad(i,h,n)]);
dv(U,n)=vector(2*n,i,sum(j=1,#U,U[j]==i-1));
coeff(L,M,n)={
 my(f=dv([0,0,0],n)-dv(M,n),g=dv(L,n)-dv(M,n),lo=vector(2*n,j,pairing(f,g,j-1,n)));
 if(n==4,return([lo[2],lo[6]]));
 [lo[3],lo[11],lo[2],lo[4],lo[10],lo[12]]
};
\\ Verify three intersections with V=mD+b counting multiplicity.
linecheck(E,W,T,n,L,m,b)={
 my(s=1,U);
 for(i=1,3,U=pt(E,W,T,L[i],n);if(#U!=2 || U[2]!=m*U[1]+b,error("point"));s*=x-U[1]);
 ck(s==x^3+E.a2*x^2+E.a4*x-(m*x+b)^2,Str(L," exact intersections"))
};
{
 my(f=[-1,1,1,-1],g=[-1,-1,1,1],ff,gg);
 forstep(e=1,-1,-2,ff=concat(f,e*f);gg=concat(g,e*g);
 ck([pairing(ff,gg,1,4),pairing(ff,gg,5,4)]==[16,e*16],Str("quotient e=",e)));
}
{
 my(E=ellinit([0,80,0,1024,0]),P=[32,384],T=[-64,0],L=[1,4,7],M=[2,5,5]);
 ck(ellmul(E,P,2)==[0,0]&&ellmul(E,T,2)==[0],"a=8 support");
 linecheck(E,P,T,4,L,4,256);linecheck(E,P,T,4,M,4,0);
 ck(coeff(L,M,4)==[6,-10],"a=8 lambdas 6,-10 -> A=4C");
}
{
 my(q=Mod(z,z^2-5),E=ellinit([0,17,0,16,0]),H=[14-6*q,90-42*q],T=[-16,0],L=[1,8,15],M=[2,11,11],L2=[2,9,13],M2=[4,10,10],m=2-q,l1,l2,l3,Lc=[5,8,11],Mc=[2,15,15]);
 ck(ellisoncurve(E,H)&&ellmul(E,H,2)==[4,20]&&ellmul(E,H,4)==[0,0]&&ellmul(E,T,2)==[0],"a=16 independent order 8,2");
 ck(ellmul(E,H,5)==[14+6*q,90+42*q],"a=16 conjugation");
 linecheck(E,H,T,8,L,m,16*m);linecheck(E,H,T,8,M,m,20-4*m);
 linecheck(E,H,T,8,L2,3,8);linecheck(E,H,T,8,M2,3,0);
 linecheck(E,H,T,8,Lc,2+q,16*(2+q));linecheck(E,H,T,8,Mc,2+q,20-4*(2+q));
 l1=coeff(L,M,8);l2=coeff(L2,M2,8);
 l3=coeff(Lc,Mc,8);
 ck(l1==[-3,3,4,2,-3,-5] && l3==[-3,3,-2,-4,5,3] && l2==[4,-6,2,-2,2,-2],"all six coordinates on each row");
 print("a=16 rows ",l1," ",l3," ",l2);
 ck(l2-l1-l3==[10,-12,0,0,0,0],"a=16 combination -> A=11C");
}
quit
