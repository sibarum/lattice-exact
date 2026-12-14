import java.math.BigInteger;
import java.util.*;
public class Cert {
  // Z12 element: a1 + a2 i + (b1 + b2 i) w
  record Z(BigInteger a1, BigInteger a2, BigInteger b1, BigInteger b2) {
    static Z of(long a1,long a2,long b1,long b2){ return new Z(BigInteger.valueOf(a1),BigInteger.valueOf(a2),BigInteger.valueOf(b1),BigInteger.valueOf(b2)); }
    static final Z ZERO = of(0,0,0,0), ONE = of(1,0,0,0);
    Z add(Z o){ return new Z(a1.add(o.a1),a2.add(o.a2),b1.add(o.b1),b2.add(o.b2)); }
    Z sub(Z o){ return new Z(a1.subtract(o.a1),a2.subtract(o.a2),b1.subtract(o.b1),b2.subtract(o.b2)); }
    Z neg(){ return new Z(a1.negate(),a2.negate(),b1.negate(),b2.negate()); }
    static BigInteger[] gm(BigInteger x1,BigInteger x2,BigInteger y1,BigInteger y2){ return new BigInteger[]{x1.multiply(y1).subtract(x2.multiply(y2)), x1.multiply(y2).add(x2.multiply(y1))}; }
    Z mul(Z o){
      BigInteger[] ac=gm(a1,a2,o.a1,o.a2), bd=gm(b1,b2,o.b1,o.b2), ad=gm(a1,a2,o.b1,o.b2), bc=gm(b1,b2,o.a1,o.a2);
      return new Z(ac[0].subtract(bd[0]), ac[1].subtract(bd[1]), ad[0].add(bc[0]).subtract(bd[0]), ad[1].add(bc[1]).subtract(bd[1]));
    }
    Z star(){ // <conj a - conj b, -conj b>
      return new Z(a1.subtract(b1), a2.negate().add(b2), b1.negate(), b2);
    }
    boolean isZero(){ return a1.signum()==0&&a2.signum()==0&&b1.signum()==0&&b2.signum()==0; }
    boolean isReal(){ return b1.signum()==0 && b2.equals(a2.shiftLeft(1)); }
    // real value a1 - sqrt3 a2
    int sign(){ BigInteger m=a1, r=a2; // m - r*sqrt3
      if (r.signum()<=0){ if (m.signum()>0) return 1; if (m.signum()==0) return r.signum()==0?0:1; return (m.multiply(m).compareTo(r.multiply(r).multiply(BigInteger.valueOf(3)))<0)?1:-1; }
      else { if (m.signum()<=0) return -1; return (m.multiply(m).compareTo(r.multiply(r).multiply(BigInteger.valueOf(3)))>0)?1:-1; }
    }
    BigInteger content(){ return a1.gcd(a2).gcd(b1).gcd(b2); }
    Z div(BigInteger g){ return new Z(a1.divide(g),a2.divide(g),b1.divide(g),b2.divide(g)); }
  }
  static Z zeta = Z.of(0,0,0,-1);
  static Z zp(int n){ n=((n%12)+12)%12; Z r=Z.ONE; for(int i=0;i<n;i++) r=r.mul(zeta); return r; }
  static Z I = Z.of(0,1,0,0);
  static int L1,L2,n;
  static Z[][] U; // [mu][site]
  static int site(int x,int y){ return ((x%L1+L1)%L1)*L2+((y%L2+L2)%L2); }
  static Z[] H(Z[] v){
    Z[] out=new Z[n]; Arrays.fill(out,Z.ZERO);
    for(int x=0;x<L1;x++)for(int y=0;y<L2;y++){
      int s=site(x,y);
      Z[] D={ v[2*s].add(v[2*s]), v[2*s+1].add(v[2*s+1]) };
      for(int mu=0;mu<2;mu++){
        int sp= mu==0?site(x+1,y):site(x,y+1), sm= mu==0?site(x-1,y):site(x,y-1);
        Z[] f={v[2*sp],v[2*sp+1]}, b={v[2*sm],v[2*sm+1]};
        Z[] gf=gam(mu,f), gb=gam(mu,b);
        Z uf=U[mu][s], ub=U[mu][sm].star();
        for(int a=0;a<2;a++){
          D[a]=D[a].add(uf.mul(gf[a].sub(f[a]))).add(ub.mul(gb[a].neg().sub(b[a])));
        }
      }
      out[2*s]=D[0]; out[2*s+1]=D[1].neg();
    }
    return out;
  }
  static Z[] gam(int mu, Z[] p){ if(mu==0) return new Z[]{p[1],p[0]}; return new Z[]{I.neg().mul(p[1]), I.mul(p[0])}; }
  static Z B(Z[] u, Z[] Hv){ Z s=Z.ZERO; for(int i=0;i<n;i++) s=s.add(u[i].star().mul(Hv[i])); return s; }
  public static void main(String[] args){
    int l1=Integer.parseInt(args[0]), l2=Integer.parseInt(args[1]), k=Integer.parseInt(args[2]), q=Integer.parseInt(args[3]);
    boolean print = args.length>4;
    L1=l1;L2=l2;n=2*L1*L2;
    U=new Z[2][L1*L2];
    for(int x=0;x<L1;x++)for(int y=0;y<L2;y++){ int s=site(x,y);
      U[1][s]=zp(q*k*x); U[0][s]= x==L1-1? zp(-q*k*L1*y) : Z.ONE; }
    // hermiticity check
    List<Z[]> us=new ArrayList<>(); List<Z[]> Hus=new ArrayList<>(); List<Z> ds=new ArrayList<>();
    Deque<Z[]> cand=new ArrayDeque<>();
    for(int i=0;i<n;i++){ Z[] e=new Z[n]; Arrays.fill(e,Z.ZERO); e[i]=Z.ONE; cand.add(e); }
    int guard=0;
    while(!cand.isEmpty() && guard++<10000){
      Z[] w=cand.poll();
      for(int p=0;p<us.size();p++){
        Z c=B(us.get(p), H(w)); // could use Hus
        if(c.isZero()) continue;
        Z d=ds.get(p); Z[] up=us.get(p);
        Z dc=new Z(d.a1, d.a2.negate(), BigInteger.ZERO, d.a2.shiftLeft(1).negate());
        Z N=d.mul(dc); Z cd=c.mul(dc);
        for(int i=0;i<n;i++) w[i]=N.mul(w[i]).sub(cd.mul(up[i]));
        BigInteger gg=BigInteger.ZERO; for(Z z: w) gg=gg.gcd(z.content()); if(gg.signum()>0) for(int i=0;i<n;i++) w[i]=w[i].div(gg);
      }
      BigInteger g=BigInteger.ZERO; boolean nz=false; for(Z z: w){ g=g.gcd(z.content()); if(!z.isZero()) nz=true; }
      if(!nz) { System.out.println("dependent?!"); continue; }
      for(int i=0;i<n;i++) w[i]=w[i].div(g);
      Z[] Hw=H(w); Z d=B(w,Hw);
      if(d.isZero()){ // isotropic: combine with next candidate
        if(cand.isEmpty()){ System.out.println("stuck isotropic"); break; }
        Z[] nx=cand.poll(); Z[] comb=new Z[n]; for(int i=0;i<n;i++) comb[i]=w[i].add(nx[i]); cand.addFirst(comb); 
        Z[] comb2=new Z[n]; for(int i=0;i<n;i++) comb2[i]=w[i].sub(nx[i]); cand.addLast(comb2);
        continue;
      }
      if(!d.isReal()) { System.out.println("non-real norm!"); return; }
      us.add(w); ds.add(d);
    }
    int pos=0,neg=0; int maxbits=0;
    for(Z d: ds){ if(d.sign()>0)pos++; else neg++; }
    for(Z[] w: us) for(Z z: w) maxbits=Math.max(maxbits, Math.max(Math.max(z.a1.bitLength(),z.a2.bitLength()),Math.max(z.b1.bitLength(),z.b2.bitLength())));
    // verify orthogonality fully
    boolean ok=true; for(int i=0;i<us.size();i++){ Z[] Hi=H(us.get(i)); for(int j=0;j<us.size();j++) if(i!=j && !B(us.get(j),Hi).isZero()) ok=false; }
    System.out.printf("%dx%d k=%d q=%d  vectors=%d/%d pos=%d neg=%d sig/2=%d maxbits=%d orth=%b%n",l1,l2,k,q,us.size(),n,pos,neg,(pos-neg)/2,maxbits,ok);
    if(args.length>5){ StringBuilder sb=new StringBuilder(); sb.append("def "+args[5]+" : List (List (ℕ × Z12)) := [\n"); for(int vi=0;vi<us.size();vi++){ Z[] w=us.get(vi); sb.append("  ["); boolean first=true; for(int i=0;i<n;i++) if(!w[i].isZero()){ if(!first) sb.append(", "); first=false; Z z=w[i]; sb.append("("+i+", ⟨⟨"+z.a1+", "+z.a2+"⟩, ⟨"+z.b1+", "+z.b2+"⟩⟩)"); } sb.append("]"+(vi<us.size()-1?",":"")+"\n"); } sb.append("]\n\n"); sb.append("def "+args[5]+"_pos : List ℕ := ["); boolean f2=true; for(int vi=0;vi<us.size();vi++) if(ds.get(vi).sign()>0){ if(!f2) sb.append(", "); f2=false; sb.append(vi);} sb.append("]\n\n"); try{ java.nio.file.Files.writeString(java.nio.file.Path.of(args[5]+".lean"), sb.toString()); }catch(Exception e){throw new RuntimeException(e);} }
    if(print){ int nzc=0; for(Z[] w: us) for(Z z: w) if(!z.isZero()) nzc++; System.out.println("nonzero entries: "+nzc); }
  }
}
