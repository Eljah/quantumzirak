package decode;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static java.lang.Math.*;
import static java.nio.charset.StandardCharsets.UTF_8;

/** Published selected outcome counts and fidelity bars. Does not generate hardware shots. */
public final class Coherent {
    static void check(boolean b){if(!b)throw new IllegalStateException("coherent input or model");}
    static List<String> in(String data)throws IOException{
        var a=Files.readAllLines(Path.of("data/coherent_"+data+".csv"));
        return a.subList(1,a.size());
    }
    static PrintWriter out(String name,String header)throws IOException{
        var w=new PrintWriter("results/coherent_"+name+".csv",UTF_8);
        w.println(header);return w;
    }

    // Li et al. figures 7 and 13. Basis inputs are real. Y is real up to a global phase.
    static final class State {
        final double[] a;
        State(int n,int b){a=new double[1<<n];a[b|18]=1;} // q1 and q4 initialized to 1
        void h(int j){
            int m=1<<j;
            for(int s=0;s<a.length;s++)if((s&m)==0){
                double x=a[s],y=a[s|m];a[s]=(x+y)/sqrt(2);a[s|m]=(x-y)/sqrt(2);
            }
        }
        void cx(int j,int k){
            int c=1<<j,m=1<<k;
            for(int s=0;s<a.length;s++)if((s&(c|m))==c){
                double x=a[s];a[s]=a[s|m];a[s|m]=x;
            }
        }
        void y(int j){
            int m=1<<j;
            for(int s=0;s<a.length;s++)if((s&m)==0){
                double x=a[s];a[s]=-a[s|m];a[s|m]=x;
            }
        }
        void u(int i,int j,int k){
            int m=(1<<i)|(1<<j)|(1<<k);
            for(int l=0;l<2;l++){
                // A triangle of CZ gives a minus sign at Hamming weights 2 and 3.
                for(int s=0;s<a.length;s++)if(Integer.bitCount(s&m)>=2)a[s]=-a[s];
                if(l==0){h(i);h(j);h(k);}
            }
        }
    }
    static void ideal()throws IOException{
        try(var out=out("ideal","device,input,projection,bell_or_c2,p0_joint,p1_joint")){
            for(boolean perth:new boolean[]{false,true})for(int b=0;b<2;b++)for(int p=0;p<2;p++){
                State v=new State(perth?6:7,b);
                v.h(2);v.cx(2,3);v.h(5);if(!perth)v.cx(5,6);
                v.u(0,1,2);v.u(3,4,5);
                for(int s=0;s<v.a.length;s++)if((s&18)!=p*18)v.a[s]=0;
                if(perth){v.y(2);v.u(2,4,5);v.y(5);}
                else{v.cx(2,3);v.h(2);}
                for(int t=0;t<(perth?1:4);t++){
                    double[] prob=new double[2];
                    for(int s=0;s<v.a.length;s++)if(perth?(s&16)!=0:((s>>2)&3)==t)
                        prob[s>>(perth?5:6)]+=v.a[s]*v.a[s];
                    int z=b^(t>>1);
                    check(abs(prob[z]-(perth?.125:.0625))<1e-12&&prob[1-z]<1e-12);
                    out.printf("%s,%d,%s,%s,%.8f,%.8f%n",perth?"Perth":"Nairobi",b,p==0?"00":"11",
                        perth?"1":new String[]{"00","01","10","11"}[t],prob[0],prob[1]);
                }
            }
        }
    }
    static final class Count {
        int n,k;
        void add(int h,boolean correct){n+=h;if(correct)k+=h;}
        void report(PrintWriter w,String rule,String b,int shots){
            w.printf("%s,%s,%d,%d,%d,%.9f,%.9f,%.9f%n",rule,b,shots,n,k,n/(double)shots,k/(double)n,k/(double)shots);
        }
    }
    static void ibm()throws IOException{
        String[] rules={"N_raw","N_Bell00","N_q3zero","N_xor","P_Grover"};
        Count[][] counts=new Count[5][3];for(var row:counts)Arrays.setAll(row,i->new Count());
        int[][] paired=new int[2][2];var outcomes=new TreeMap<String,int[]>();
        var seen=new HashSet<String>();
        for(String line:in("ibm")){
            var c=line.split(",");boolean p=c[0].equals("Perth");
            int b=Integer.parseInt(c[2]),n=Integer.parseInt(c[4]);String s=c[3];
            check((b==0||b==1)&&n>0&&seen.add(c[0]+b+s));
            check(Integer.parseInt(c[1])==(p?15:9+2*b)&&s.length()==(p?4:5));
            int y=s.charAt(0)-48;
            check(p?s.endsWith("100")||s.endsWith("111"):c[0].equals("Nairobi")&&s.charAt(1)==s.charAt(4));
            int bit=s.charAt(2)-48;
            if(!p){
                outcomes.computeIfAbsent(s,k->new int[2])[b]=n;
                if(bit==1)paired[b][y==b?1:0]+=n;
            }
            boolean[] accept={!p,!p&&s.substring(2,4).equals("00"),!p&&bit==0,!p,p};
            for(int j=0;j<5;j++)if(accept[j]){
                int pred=j==3?y^bit:y;
                counts[j][b].add(n,pred==b);counts[j][2].add(n,pred==b);
            }
        }
        check(seen.size()==40&&outcomes.size()==16);
        try(var w=out("ibm","rule,input,attempts,accepted,correct,coverage,accuracy_given_accepted,correct_per_attempt")){
            for(int j=0;j<5;j++)for(int b=0;b<3;b++)counts[j][b].report(w,rules[j],b==2?"both":""+b,b==2?40000:20000);
        }
        try(var w=out("patterns","outcome,n0,n1,predicted,empirical_margin")){
            int correct=0;
            for(var e:outcomes.entrySet()){
                String s=e.getKey();int[] v=e.getValue();int pred=(s.charAt(0)-48)^(s.charAt(2)-48);
                int margin=v[pred]-v[1-pred];correct+=max(v[0],v[1]);
                w.printf("%s,%d,%d,%d,%d%n",s,v[0],v[1],pred,margin);
            }
            check(correct==counts[3][2].k);
        }
        try(var w=out("paired","input,n,improved,worsened,difference,approx_se,approx_lo,approx_hi")){
            int plus=0,minus=0;double var=0;
            for(int b=0;b<3;b++){
                int n=counts[0][b].n;
                int g=b==2?plus:paired[b][0],l=b==2?minus:paired[b][1];
                double d=(g-l)/(double)n;
                check(g-l==counts[3][b].k-counts[0][b].k);
                double v=b==2?var:(g+l-n*d*d)*n/(n-1);
                double se=sqrt(v)/n;
                w.printf("%s,%d,%d,%d,%.9f,%.9f,%.9f,%.9f%n",b==2?"both":""+b,n,g,l,d,se,d-1.96*se,d+1.96*se);
                if(b<2){var+=v;plus+=g;minus+=l;}
            }
        }
    }

    static double[] bloch(double[] f,int bit){return new double[]{2*f[1]-1,(1-2*bit)*(2*f[2*bit]-1)};}
    static void ions()throws IOException{
        double[][] v=new double[2][3],lo=new double[2][3],hi=new double[2][3];
        int i=0;
        for(String line:in("ion")){
            var c=line.split(",");int j=i/3,k=i%3;
            check(Integer.parseInt(c[0])==2+j&&c[2].equals(new String[]{"Z+","Y+","Z-"}[k]));
            v[j][k]=Double.parseDouble(c[3]);lo[j][k]=Double.parseDouble(c[4]);hi[j][k]=Double.parseDouble(c[5]);
            check(lo[j][k]<v[j][k]&&v[j][k]<hi[j][k]);i++;
        }
        check(i==6);
        try(var out=out("ion","input,unfiltered,postselected,difference,box_lo,box_hi")){
            double u=0,p=0,min=0,max=0;
            for(int k=0;k<3;k++){
                double a=v[0][k],b=v[1][k],left=lo[1][k]-hi[0][k],right=hi[1][k]-lo[0][k];
                out.printf("%s,%.9f,%.9f,%.9f,%.9f,%.9f%n",new String[]{"Z+","Y+","Z-"}[k],a,b,b-a,left,right);
                u+=a;p+=b;min+=left;max+=right;
            }
            out.printf("equal,%.9f,%.9f,%.9f,%.9f,%.9f%n",u/3,p/3,(p-u)/3,min/3,max/3);
        }
        // A single hypothetical measure-and-prepare instrument with a fair success flag.
        try(var out=out("classical","flag,measured_z,x,y,z,bloch_norm,min_eigenvalue")){
            for(int bit=0;bit<2;bit++){
                double[] a=bloch(v[0],bit),b=bloch(v[1],bit);
                for(int ok=0;ok<2;ok++){
                    double y=ok==1?b[0]:2*a[0]-b[0],z=ok==1?b[1]:2*a[1]-b[1];
                    double length=hypot(y,z);check(length<=1);
                    out.printf("%d,%d,0,%.10f,%.10f,%.10f,%.10f%n",ok,bit,y,z,length,(1-length)/2);
                }
            }
        }
    }
    public static void main(String[] args)throws Exception{
        Locale.setDefault(Locale.ROOT);Files.createDirectories(Path.of("results"));
        ideal();ibm();ions();
    }
}
