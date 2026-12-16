package records;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;
import static java.nio.charset.StandardCharsets.*;
import static java.lang.Math.*;

/** Unanimity of actual Z strings versus many pairwise agreements.
 * Confidence budgets .005 joint, .010 all pairs and balances, .0025 extremes,
 * .0075 conditional errors, .025 parity (Cats). The greedy search gives examples, not optimality proofs. */
public final class Joint {
    static final int N=100, M=40000, W=M/64;
    static long[][] bits=new long[N][W];
    static int[] counts=new int[N+1];
    static double[][] lim=new double[N][N];
    static double[] balance=new double[N];
    static int[][] paths=new int[N][N];
    static int[][] matches=new int[N][N];
    static double pairLog=log((2*4950+200)/.010);
    static void check(boolean b){if(!b)throw new IllegalArgumentException("bad Kingston input");}
    static void read()throws IOException{
        try(var in=new BufferedReader(new InputStreamReader(new GZIPInputStream(Files.newInputStream(Path.of("data/cats_strings.txt.gz"))),US_ASCII))){
            int start=0,n=0;
            for(String l;(l=in.readLine())!=null;){
                int end=start+Integer.parseInt(l.substring(101));
                check(l.charAt(100)==' '&&end>start&&end<=M);
                int weight=0;
                for(int i=0;i<N;i++){
                    char c=l.charAt(i);check(c=='0'||c=='1');
                    if(c=='1'){
                        weight++;
                        for(int j=start;j<end;j++)bits[i][j/64]|=1L<<(j%64);
                    }
                }
                counts[weight]+=end-start;start=end;n++;
            }
            check(start==M&&n==24030&&counts[0]==3671&&counts[N]==995);
        }
        for(int i=0;i<N;i++){
            int ones=0;for(long b:bits[i])ones+=Long.bitCount(b);
            balance[i]=Nquire.lower(min(ones,M-ones)/(double)M,M,pairLog);
            for(int j=0;j<i;j++){
                int cnt=0;for(int k=0;k<W;k++)cnt+=Long.bitCount(bits[i][k]^bits[j][k]);
                lim[i][j]=lim[j][i]=Nquire.upper(cnt/(double)M,M,pairLog);
            }
        }
    }
    static double jointBound(int matches,int size){
        double lb=log(2*N/.005);
        for(int j=1;j<=size;j++)lb+=log((N+1-j)/(double)j);
        return Nquire.lower(matches/(double)M,M,lb);
    }
    static void greedy(int s){
        boolean[] used=new boolean[N];
        long[] active=new long[W];Arrays.fill(active,-1L);
        paths[s][0]=s;used[s]=true;matches[s][0]=M;
        for(int i=1;i<N;i++){
            int best=-1,pick=-1;
            for(int b=0;b<N;b++)if(!used[b]){
                int cnt=0;
                for(int k=0;k<W;k++)cnt+=Long.bitCount(active[k]&~(bits[s][k]^bits[b][k]));
                if(cnt>best){best=cnt;pick=b;}
            }
            paths[s][i]=pick;matches[s][i]=best;used[pick]=true;
            for(int k=0;k<W;k++)active[k]&=~(bits[s][k]^bits[pick][k]);
        }
        check(matches[s][N-1]==counts[0]+counts[N]);
    }
    static String list(int[] a,int size){
        var s=new StringJoiner(" ");for(int i=0;i<size;i++)s.add(Integer.toString(a[i]));
        return s.toString();
    }
    public static void main(String[] args)throws IOException{
        Locale.setDefault(Locale.ROOT);Files.createDirectories(Path.of("results"));read();
        for(int s=0;s<N;s++)greedy(s);
        try(var out=new PrintWriter("results/joint_groups.csv",UTF_8);
            var sets=new PrintWriter("results/joint_pairs.csv",UTF_8)){
            out.println("copies,seed,unanimous,frequency,lower,upper,indices");
            sets.println("seed,balance_lower,copies,unanimous,frequency,lower,upper,indices");
            for(int i=1;i<N;i++){
                int s=0;for(int j=1;j<N;j++)if(matches[j][i]>matches[s][i])s=j;
                int m=matches[s][i];
                out.printf("%d,%d,%d,%.9f,%.9f,%.9f,%s\n",i,s,m,m/(double)M,jointBound(m,i+1),
                    1-jointBound(M-m,i+1),list(paths[s],i+1));
            }
            for(int s=0;s<N;s++){
                int n=1;int[] subset=new int[N];subset[0]=s;
                long[] same=new long[W];Arrays.fill(same,-1L);
                for(int b=0;b<N;b++)if(b!=s&&lim[s][b]<=.1){
                    subset[n++]=b;
                    for(int k=0;k<W;k++)same[k]&=~(bits[s][k]^bits[b][k]);
                }
                int m=0;for(long a:same)m+=Long.bitCount(a);
                sets.printf("%d,%.9f,%d,%d,%.9f,%.9f,%.9f,%s\n",s,balance[s],n-1,m,m/(double)M,jointBound(m,n),
                    1-jointBound(M-m,n),list(subset,n));
            }
        }
        double c=Double.parseDouble(Files.readAllLines(Path.of("results/cats_global.csv")).get(1).split(",")[7]);
        double b=log(2/.0025),p0=Nquire.upper((double)counts[0]/M,M,b),p1=Nquire.upper((double)counts[N]/M,M,b);
        try(var out=new PrintWriter("results/joint_loss.csv",UTF_8)){
            out.println("copies,coherence_lo,p0_hi,p1_hi,max_initial,loss_per_copy_loose,loss_per_copy_using_populations");
            for(int i=1;i<N;i++){
                double cap=2*sqrt(p0*p1);
                out.printf("%d,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f\n",i,c,p0,p1,cap,1-pow(c,1.0/i),1-pow(c/cap,1.0/i));
            }
        }
    }
}
