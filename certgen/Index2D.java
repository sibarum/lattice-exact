import java.util.*;
public class Index2D {
  // complex as double[2]
  static int L1, L2; static int n;
  static double[][] Ure, Uim; // [mu][site]
  static int site(int x,int y){ return ((x%L1+L1)%L1)*L2 + ((y%L2+L2)%L2); }
  // link phase in units of 30 degrees
  static int[][] link;
  public static void main(String[] a){
    int[][] cases = {{3,4,1},{3,4,-1},{4,3,1},{4,6,1},{4,6,2},{6,6,1},{6,6,3},{6,4,-2},{3,4,0},{2,6,1},{2,2,3},{4,6,3},{6,6,2},{6,8,2},{6,8,4}};
    for (int[] c: cases) for (double M: new double[]{1.0}) for (int q: new int[]{1,3,9,-3}) run(c[0],c[1],c[2],M,q);
  }
  static void run(int l1,int l2,int k,double M,int q){
    L1=l1;L2=l2; int N=L1*L2; n=2*N;
    if (((k*L1*L2)%12+12)%12!=0) { System.out.println("skip "+l1+"x"+l2+" k="+k); return; }
    link = new int[2][N];
    for(int x=0;x<L1;x++)for(int y=0;y<L2;y++){
      link[1][site(x,y)] = k*x;
      link[0][site(x,y)] = (x==L1-1)? -k*L1*y : 0;
    }
    double[][] Hr=new double[n][n], Hi=new double[n][n];
    // D_W (scaled by 2): diag (2*d*r - 2M) ; hops
    double diag = 4 - 2*M;
    // gamma1 = sigma1, gamma2 = sigma2
    double[][][] gr = {{{0,1},{1,0}},{{0,0},{0,0}}}; double[][][] gi={{{0,0},{0,0}},{{0,-1},{1,0}}};
    double[][] Dr=new double[n][n], Di=new double[n][n];
    for(int x=0;x<L1;x++)for(int y=0;y<L2;y++){
      int s=site(x,y);
      for(int a=0;a<2;a++){ Dr[2*s+a][2*s+a]+=diag; }
      for(int mu=0;mu<2;mu++){
        int sp = mu==0? site(x+1,y):site(x,y+1);
        int sm = mu==0? site(x-1,y):site(x,y-1);
        double ph = Math.PI/6*q*link[mu][s]; double cf=Math.cos(ph), sf=Math.sin(ph);
        double phm = -Math.PI/6*q*link[mu][sm]; double cb=Math.cos(phm), sb=Math.sin(phm);
        for(int a=0;a<2;a++)for(int b=0;b<2;b++){
          // forward: (gamma - r) U psi(x+mu); backward: (-gamma - r) U* psi(x-mu)
          double fr = gr[mu][a][b] - (a==b?1:0), fi = gi[mu][a][b];
          double br = -gr[mu][a][b] - (a==b?1:0), bi = -gi[mu][a][b];
          Dr[2*s+a][2*sp+b] += fr*cf - fi*sf; Di[2*s+a][2*sp+b] += fr*sf + fi*cf;
          Dr[2*s+a][2*sm+b] += br*cb - bi*sb; Di[2*s+a][2*sm+b] += br*sb + bi*cb;
        }
      }
    }
    // H = gamma5 D, gamma5 = sigma3
    for(int i=0;i<n;i++){ double sg = (i%2==0)?1:-1; for(int j=0;j<n;j++){ Hr[i][j]=sg*Dr[i][j]; Hi[i][j]=sg*Di[i][j]; } }
    double herm=0; for(int i=0;i<n;i++)for(int j=0;j<n;j++){ herm=Math.max(herm,Math.abs(Hr[i][j]-Hr[j][i])+Math.abs(Hi[i][j]+Hi[j][i])); }
    int m=2*n; double[][] A=new double[m][m];
    for(int i=0;i<n;i++)for(int j=0;j<n;j++){ A[i][j]=Hr[i][j]; A[i+n][j+n]=Hr[i][j]; A[i][j+n]=-Hi[i][j]; A[i+n][j]=Hi[i][j]; }
    double[] ev = jacobi(A);
    int pos=0,neg=0; double gap=1e9; for(double e: ev){ if(e>0)pos++; else neg++; gap=Math.min(gap,Math.abs(e)); }
    System.out.printf("%dx%d k=%d q=%d Q=%d M=%.1f  herm=%.1e  pos=%d neg=%d  -sig/2=%d  minEig=%.3f%n",l1,l2,k,q,q*k*l1*l2/12,M,herm,pos/2,neg/2,(neg-pos)/4,gap/2);
  }
  static double[] jacobi(double[][] A){
    int m=A.length;
    for(int sweep=0;sweep<100;sweep++){
      double off=0; for(int i=0;i<m;i++)for(int j=i+1;j<m;j++) off+=A[i][j]*A[i][j];
      if(off<1e-22) break;
      for(int p=0;p<m;p++)for(int r=p+1;r<m;r++){
        if(Math.abs(A[p][r])<1e-300) continue;
        double th=(A[r][r]-A[p][p])/(2*A[p][r]);
        double t=Math.signum(th)/(Math.abs(th)+Math.sqrt(th*th+1)); if(th==0)t=1;
        double c=1/Math.sqrt(t*t+1), s=t*c;
        for(int k=0;k<m;k++){ double akp=A[k][p], akr=A[k][r]; A[k][p]=c*akp-s*akr; A[k][r]=s*akp+c*akr; }
        for(int k=0;k<m;k++){ double apk=A[p][k], ark=A[r][k]; A[p][k]=c*apk-s*ark; A[r][k]=s*apk+c*ark; }
      }
    }
    double[] e=new double[m]; for(int i=0;i<m;i++)e[i]=A[i][i]; return e;
  }
}
