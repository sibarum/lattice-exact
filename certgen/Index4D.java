public class Index4D {
  static int[] L; static int N;
  static int site(int[] x){ int s=0; for(int m=0;m<4;m++){ s = s*L[m] + ((x[m]%L[m])+L[m])%L[m]; } return s; }
  public static void main(String[] a){
    int[][] cases={{2,3,2,3,2,2},{2,3,2,3,2,-2},{2,3,2,3,2,0},{3,2,3,2,2,2},{1,6,1,6,2,2},{2,3,2,3,4,4},{2,3,2,3,2,4},{2,2,2,2,3,3},{3,4,2,3,1,2},{2,6,2,3,1,2}};
    int[] qs={1,11,2};
    for(int[] c: cases) for(int q: qs) run(c,q);
  }
  static void run(int[] c,int q){
    L=new int[]{c[0],c[1],c[2],c[3]}; int k=c[4], kk=c[5];
    N=L[0]*L[1]*L[2]*L[3]; int n=4*N;
    int[][] link=new int[4][N];
    int[] x=new int[4];
    for(x[0]=0;x[0]<L[0];x[0]++)for(x[1]=0;x[1]<L[1];x[1]++)for(x[2]=0;x[2]<L[2];x[2]++)for(x[3]=0;x[3]<L[3];x[3]++){
      int s=site(x);
      link[1][s]=k*x[0]; link[0][s]= x[0]==L[0]-1 ? -k*L[0]*x[1] : 0;
      link[3][s]=kk*x[2]; link[2][s]= x[2]==L[2]-1 ? -kk*L[2]*x[3] : 0;
    }
    // gammas: chiral basis, complex 4x4 as re/im
    double[][][] gr=new double[4][4][4], gi=new double[4][4][4];
    double[][][] sr={{{0,1},{1,0}},{{0,0},{0,0}},{{1,0},{0,-1}}}, si={{{0,0},{0,0}},{{0,-1},{1,0}},{{0,0},{0,0}}};
    for(int m=0;m<3;m++) for(int i=0;i<2;i++)for(int j=0;j<2;j++){
      // upper right: -i sigma ; lower left: i sigma
      gr[m][i][j+2]= si[m][i][j]; gi[m][i][j+2]= -sr[m][i][j];
      gr[m][i+2][j]= -si[m][i][j]; gi[m][i+2][j]= sr[m][i][j];
    }
    for(int i=0;i<2;i++){ gr[3][i][i+2]=1; gr[3][i+2][i]=1; }
    double[][] Hr=new double[n][n], Hi=new double[n][n];
    double diag=8-2*1.0; // 2*d*r - 2M with M=1, d=4
    for(x[0]=0;x[0]<L[0];x[0]++)for(x[1]=0;x[1]<L[1];x[1]++)for(x[2]=0;x[2]<L[2];x[2]++)for(x[3]=0;x[3]<L[3];x[3]++){
      int s=site(x);
      for(int a=0;a<4;a++) Hr[4*s+a][4*s+a]+=diag;
      for(int mu=0;mu<4;mu++){
        int[] xp=x.clone(); xp[mu]++; int[] xm=x.clone(); xm[mu]--;
        int sp=site(xp), sm=site(xm);
        double ph=Math.PI/6*q*link[mu][s], cf=Math.cos(ph), sf=Math.sin(ph);
        double pb=-Math.PI/6*q*link[mu][sm], cb=Math.cos(pb), sb=Math.sin(pb);
        for(int aa=0;aa<4;aa++)for(int b=0;b<4;b++){
          double fr=gr[mu][aa][b]-(aa==b?1:0), fi=gi[mu][aa][b];
          double br=-gr[mu][aa][b]-(aa==b?1:0), bi=-gi[mu][aa][b];
          Hr[4*s+aa][4*sp+b]+=fr*cf-fi*sf; Hi[4*s+aa][4*sp+b]+=fr*sf+fi*cf;
          Hr[4*s+aa][4*sm+b]+=br*cb-bi*sb; Hi[4*s+aa][4*sm+b]+=br*sb+bi*cb;
        }
      }
    }
    for(int i=0;i<n;i++){ double sg=(i%4<2)?1:-1; for(int j=0;j<n;j++){ Hr[i][j]*=sg; Hi[i][j]*=sg; } }
    double herm=0; for(int i=0;i<n;i++)for(int j=0;j<n;j++) herm=Math.max(herm,Math.abs(Hr[i][j]-Hr[j][i])+Math.abs(Hi[i][j]+Hi[j][i]));
    int[] in = inertia(Hr,Hi);
    System.out.printf("%dx%dx%dx%d k12=%d k34=%d q=%d  herm=%.0e  pos=%d neg=%d zero=%d  sig/2=%d%n",L[0],L[1],L[2],L[3],k,kk,q,herm,in[0],in[1],in[2],(in[0]-in[1])/2);
  }
  // inertia of complex Hermitian via LDL* with Bunch-Kaufman-free approach: realify and use symmetric pivoted elimination (2x2 pivots)
  static int[] inertia(double[][] Hr,double[][] Hi){
    int n=Hr.length, m=2*n; double[][] A=new double[m][m];
    for(int i=0;i<n;i++)for(int j=0;j<n;j++){ A[i][j]=Hr[i][j]; A[i+n][j+n]=Hr[i][j]; A[i][j+n]=-Hi[i][j]; A[i+n][j]=Hi[i][j]; }
    int pos=0,neg=0,zero=0; boolean[] done=new boolean[m]; double tol=1e-9;
    int remaining=m;
    while(remaining>0){
      // choose largest diagonal
      int p=-1; double best=0; for(int i=0;i<m;i++) if(!done[i] && Math.abs(A[i][i])>best){best=Math.abs(A[i][i]);p=i;}
      double offbest=0; int oi=-1,oj=-1; for(int i=0;i<m;i++) if(!done[i]) for(int j=i+1;j<m;j++) if(!done[j] && Math.abs(A[i][j])>offbest){offbest=Math.abs(A[i][j]);oi=i;oj=j;}
      if(best>tol && best>=0.5*offbest){
        double d=A[p][p]; if(d>0)pos++; else neg++;
        for(int i=0;i<m;i++) if(!done[i]&&i!=p){ double f=A[i][p]/d; if(f!=0) for(int j=0;j<m;j++) if(!done[j]) A[i][j]-=f*A[p][j]; }
        done[p]=true; remaining--;
      } else if(offbest>tol){
        // 2x2 pivot: indefinite-ish block [[a,b],[b,c]]
        double a=A[oi][oi], b=A[oi][oj], cc=A[oj][oj]; double det=a*cc-b*b;
        if(det<0){pos++;neg++;} else { if(a+cc>0) pos+=2; else neg+=2; }
        for(int i=0;i<m;i++) if(!done[i]&&i!=oi&&i!=oj){
          double u=A[i][oi], v=A[i][oj];
          double f1=( cc*u - b*v)/det, f2=(-b*u + a*v)/det;
          for(int j=0;j<m;j++) if(!done[j]) A[i][j]-= f1*A[oi][j]+f2*A[oj][j];
        }
        done[oi]=true; done[oj]=true; remaining-=2;
      } else { for(int i=0;i<m;i++) if(!done[i]){zero++;done[i]=true;remaining--;} }
    }
    return new int[]{pos/2,neg/2,zero/2};
  }
}
