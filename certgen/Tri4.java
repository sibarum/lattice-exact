import java.math.BigInteger;
import java.util.*;
public class Tri4 {
  // reuse Cert.Z
  static Cert.Z Z0=Cert.Z.ZERO, Z1=Cert.Z.ONE, I=Cert.Z.of(0,1,0,0);
  static int[] L; static int N,n;
  static Cert.Z[][] U;
  static int site(int[] x){ int s=0; for(int m=0;m<4;m++) s=s*L[m]+((x[m]%L[m])+L[m])%L[m]; return s; }
  static int[] coords(int s){ int[] x=new int[4]; for(int m=3;m>=0;m--){ x[m]=s%L[m]; s/=L[m]; } return x; }
  // 4D chiral gammas acting on 4-component p: returns gamma_mu p
  static Cert.Z[] gam(int mu, Cert.Z[] p){
    // chiral basis: gamma_k = [[0,-i s_k],[i s_k,0]] k=1..3 ; gamma_4=[[0,1],[1,0]] ; here mu=0..3 -> use mu=3 for gamma_4
    Cert.Z[] lo={p[2],p[3]}, hi={p[0],p[1]};
    Cert.Z[] r=new Cert.Z[4];
    if(mu==3){ r[0]=lo[0]; r[1]=lo[1]; r[2]=hi[0]; r[3]=hi[1]; return r; }
    Cert.Z[] sl=sig(mu,lo), sh=sig(mu,hi);
    Cert.Z mi=I.neg();
    r[0]=mi.mul(sl[0]); r[1]=mi.mul(sl[1]); r[2]=I.mul(sh[0]); r[3]=I.mul(sh[1]); return r;
  }
  static Cert.Z[] sig(int k, Cert.Z[] p){
    if(k==0) return new Cert.Z[]{p[1],p[0]};
    if(k==1) return new Cert.Z[]{I.neg().mul(p[1]), I.mul(p[0])};
    return new Cert.Z[]{p[0], p[1].neg()};
  }
  static Cert.Z[] H(Cert.Z[] v){
    Cert.Z[] out=new Cert.Z[n];
    for(int s=0;s<N;s++){
      int[] x=coords(s);
      Cert.Z[] D=new Cert.Z[4]; for(int a=0;a<4;a++) D[a]=v[4*s+a].add(v[4*s+a]).add(v[4*s+a]).add(v[4*s+a]).add(v[4*s+a]).add(v[4*s+a]); // diag 8-2 = 6
      for(int mu=0;mu<4;mu++){
        int[] xp=x.clone(); xp[mu]++; int[] xm=x.clone(); xm[mu]--;
        int sp=site(xp), sm=site(xm);
        Cert.Z[] f=new Cert.Z[4], b=new Cert.Z[4]; for(int a=0;a<4;a++){f[a]=v[4*sp+a]; b[a]=v[4*sm+a];}
        Cert.Z[] gf=gam(mu,f), gb=gam(mu,b); Cert.Z uf=U[mu][s], ub=U[mu][sm].star();
        for(int a=0;a<4;a++) D[a]=D[a].add(uf.mul(gf[a].sub(f[a]))).add(ub.mul(gb[a].neg().sub(b[a])));
      }
      for(int a=0;a<4;a++) out[4*s+a]= a<2? D[a] : D[a].neg();
    }
    return out;
  }
  static Cert.Z B(Cert.Z[] u, Cert.Z[] Hv){ Cert.Z s=Z0; for(int i=0;i<n;i++) s=s.add(u[i].star().mul(Hv[i])); return s; }
  public static void main(String[] a){
    L=new int[]{Integer.parseInt(a[0]),Integer.parseInt(a[1]),Integer.parseInt(a[2]),Integer.parseInt(a[3])};
    int k=Integer.parseInt(a[4]), kk=Integer.parseInt(a[5]), q=Integer.parseInt(a[6]);
    N=L[0]*L[1]*L[2]*L[3]; n=4*N; U=new Cert.Z[4][N];
    for(int s=0;s<N;s++){ int[] x=coords(s);
      U[1][s]=Cert.zp(q*k*x[0]); U[0][s]= x[0]==L[0]-1? Cert.zp(-q*k*L[0]*x[1]) : Z1;
      U[3][s]=Cert.zp(q*kk*x[2]); U[2][s]= x[2]==L[2]-1? Cert.zp(-q*kk*L[2]*x[3]) : Z1; }
    // triangular Gram-Schmidt in natural order
    List<Cert.Z[]> vs=new ArrayList<>(); List<Cert.Z> ds=new ArrayList<>();
    long t0=System.currentTimeMillis();
    for(int j=0;j<n;j++){
      Cert.Z[] w=new Cert.Z[n]; Arrays.fill(w,Z0); w[j]=Z1;
      Cert.Z[] Hw=H(w);
      for(int p=0;p<j;p++){
        Cert.Z c=Z0; Cert.Z[] up=vs.get(p); for(int i=0;i<=p;i++) c=c.add(up[i].star().mul(Hw[i])); // B(v_p, w) with v_p support <= p ... uses Hw (current)
        if(c.isZero()) continue;
        Cert.Z d=ds.get(p);
        Cert.Z dc=new Cert.Z(d.a1(), d.a2().negate(), BigInteger.ZERO, d.a2().shiftLeft(1).negate());
        Cert.Z Nn=d.mul(dc), cd=c.mul(dc);
        for(int i=0;i<n;i++) w[i]=Nn.mul(w[i]).sub(cd.mul(up[i]));
        BigInteger g=BigInteger.ZERO; for(Cert.Z z: w) g=g.gcd(z.content()); if(g.signum()>0) for(int i=0;i<n;i++) w[i]=w[i].div(g);
        Hw=H(w);
      }
      Cert.Z d=B(w,Hw);
      if(d.isZero()){ System.out.println("isotropic pivot at "+j); return; }
      vs.add(w); ds.add(d);
      if(j%24==0) System.out.println("j="+j+" t="+(System.currentTimeMillis()-t0)+"ms");
    }
    int pos=0,neg=0,maxbits=0; long nnz=0, bits=0;
    for(Cert.Z d: ds){ if(d.sign()>0)pos++; else neg++; }
    for(Cert.Z[] w: vs) for(Cert.Z z: w) if(!z.isZero()){ nnz++; int b=Math.max(Math.max(z.a1().bitLength(),z.a2().bitLength()),Math.max(z.b1().bitLength(),z.b2().bitLength())); maxbits=Math.max(maxbits,b); bits+=b; }
    if(a.length>7){ StringBuilder lb=new StringBuilder(); lb.append("def "+a[7]+"_links : List (List (List (List (List Z12)))) := ["); for(int mu=0;mu<4;mu++){ lb.append(mu>0?",":"").append("["); for(int x0=0;x0<L[0];x0++){ lb.append(x0>0?",":"").append("["); for(int x1=0;x1<L[1];x1++){ lb.append(x1>0?",":"").append("["); for(int x2=0;x2<L[2];x2++){ lb.append(x2>0?",":"").append("["); for(int x3=0;x3<L[3];x3++){ Cert.Z z=U[mu][site(new int[]{x0,x1,x2,x3})]; lb.append(x3>0?",":"").append("⟨⟨"+z.a1()+","+z.a2()+"⟩,⟨"+z.b1()+","+z.b2()+"⟩⟩"); } lb.append("]"); } lb.append("]"); } lb.append("]"); } lb.append("]"); } lb.append("]\n\n"); try{ java.nio.file.Files.writeString(java.nio.file.Path.of(a[7]+"_links.lean"), lb.toString()); }catch(Exception e){ throw new RuntimeException(e);} }
    if(a.length>7){ StringBuilder fb=new StringBuilder(); String nm=a[7]; fb.append("def "+nm+"_vecs : List (List Z12) := [\n"); for(int j=0;j<n;j++){ Cert.Z[] w=vs.get(j); for(int c=j+1;c<n;c++) if(!w[c].isZero()) throw new RuntimeException("not triangular"); fb.append(" ["); for(int c=0;c<=j;c++){ Cert.Z z=w[c]; fb.append(c>0?",":""); fb.append("⟨⟨"+z.a1()+","+z.a2()+"⟩,⟨"+z.b1()+","+z.b2()+"⟩⟩"); } fb.append("]"+(j<n-1?",":"")+"\n"); } fb.append("]\n\ndef "+nm+"_pos : List ℕ := ["); boolean ff=true; for(int j=0;j<n;j++) if(ds.get(j).sign()>0){ fb.append(ff?"":", ").append(j); ff=false; } fb.append("]\n"); try{ java.nio.file.Files.writeString(java.nio.file.Path.of(nm+"_flat.lean"), fb.toString()); }catch(Exception e){ throw new RuntimeException(e);} }
    if(a.length>7){ StringBuilder sb=new StringBuilder(); String nm=a[7]; sb.append("def "+nm+" : List (List (List (List (List (List Z12))))) := [\n"); for(int j=0;j<n;j++){ Cert.Z[] w=vs.get(j); sb.append(" ["); for(int x0=0;x0<L[0];x0++){ sb.append(x0>0?",":"").append("["); for(int x1=0;x1<L[1];x1++){ sb.append(x1>0?",":"").append("["); for(int x2=0;x2<L[2];x2++){ sb.append(x2>0?",":"").append("["); for(int x3=0;x3<L[3];x3++){ sb.append(x3>0?",":"").append("["); for(int c=0;c<4;c++){ Cert.Z z=w[4*site(new int[]{x0,x1,x2,x3})+c]; sb.append(c>0?",":""); if(z.isZero()) sb.append("0"); else sb.append("⟨⟨"+z.a1()+","+z.a2()+"⟩,⟨"+z.b1()+","+z.b2()+"⟩⟩"); } sb.append("]"); } sb.append("]"); } sb.append("]"); } sb.append("]"); } sb.append("]"+(j<n-1?",":"")+"\n"); } sb.append("]\n\ndef "+nm+"_pos : List ℕ := ["); boolean f=true; for(int j=0;j<n;j++) if(ds.get(j).sign()>0){ sb.append(f?"":", ").append(j); f=false; } sb.append("]\n\n"); try{ java.nio.file.Files.writeString(java.nio.file.Path.of(nm+".lean"), sb.toString()); }catch(Exception e){ throw new RuntimeException(e);} }
    System.out.printf("pos=%d neg=%d sig/2=%d nnz=%d maxbits=%d avgbits=%.1f%n",pos,neg,(pos-neg)/2,nnz,maxbits,(double)bits/nnz);
  }
}
