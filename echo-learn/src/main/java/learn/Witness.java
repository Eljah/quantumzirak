package learn;

import java.io.IOException;
import java.util.*;
import static java.lang.Math.*;

/** Local prediction for a second layer if reading wire 11 induces other dephasing. */
public final class Witness {
    record Z(double re,double im){
        Z plus(Z b){return new Z(re+b.re,im+b.im);}
        Z times(Z b){return new Z(re*b.re-im*b.im,im*b.re+re*b.im);}
        double norm(){return re*re+im*im;}
    }
    static Z expi(double angle,double length){return new Z(length*cos(angle),length*sin(angle));}
    // Decomposition in checks/exact/generate.py, first qubit the most significant.
    static Z[][] gate(String[] r){
        double[] a=new double[6];for(int i=0;i<6;i++)a[i]=Double.parseDouble(r[i+2]);
        Z[][] u=new Z[4][4];
        for(int j=0;j<4;j++)for(int i=0;i<4;i++){
            double pre=((2*(j>>1)-1)*a[0]+(2*(j&1)-1)*a[1])/2;
            double post=((2*(i>>1)-1)*a[4]+(2*(i&1)-1)*a[5])/2;
            double b=a[2]-PI/4;
            if(Integer.bitCount(i)!=Integer.bitCount(j))u[i][j]=new Z(0,0);
            else if(j==0||j==3)u[i][j]=expi(pre+post-b,1.);
            else if(i==j)u[i][j]=expi(pre+post+b-PI/2,cos(2*a[3]));
            else u[i][j]=expi(pre+post+b,sin(2*a[3]));
        }
        return u;
    }
    static Z[] apply(Z[][] u,int shift,Z[] x){
        Z[] z=new Z[x.length];
        for(int i=0;i<z.length;i++){
            z[i]=new Z(0,0);
            for(int j=0;j<4;j++){
                int id=(i&~(3<<shift))|(j<<shift);
                z[i]=z[i].plus(u[(i>>shift)&3][j].times(x[id]));
            }
        }
        return z;
    }
    static int choose(int n,int r){
        if(r<0||r>n)return 0;
        int c=1;for(int i=1;i<=r;i++)c=c*(n+1-i)/i;
        return c;
    }
    static void run()throws IOException{
        Map<Integer,Z[][]> gates=new HashMap<>();
        for(var r:Study.load("data/gates"))gates.put(100*Study.i(r,0)+Study.i(r,1),gate(r));
        try(var out=Study.output("witness","Q,wire,usual,extra,deviation_pp")){
            for(int q:new int[]{9,10})for(int wire:new int[]{0,14}){
                double usual=0,extra=0,norm=0;
                int n=wire==0?2:4;
                for(int r=0;r<=n;r++){
                    double prob=(double)choose(18-n,q-r)/choose(18,q);
                    Z[] x=new Z[1<<n];
                    for(int i=0;i<x.length;i++)x[i]=new Z(Integer.bitCount(i)==r?1:0,0);
                    if(n==2)x=apply(gates.get(0),0,x);
                    else x=apply(gates.get(14),0,apply(gates.get(12),2,x));
                    var z=n==2?x:apply(gates.get(113),1,x);
                    for(int i=0;i<x.length;i++){
                        norm+=prob*z[i].norm();
                        if((i&2)!=0)usual+=prob*z[i].norm();
                        if(n==2){if((i&2)!=0)extra+=prob*x[i].norm();}
                        else for(int j=1;j<=3;j+=2)extra+=prob*x[i].norm()*gates.get(113)[j][(i>>1)&3].norm();
                    }
                }
                Study.require(abs(norm-1)<1e-12,"Local normalization");
                if(wire==0)Study.require(abs(usual-extra)<1e-12,"Boundary control");
                out.printf("%d,%d,%.14f,%.14f,%.11f%n",q,wire,usual,extra,100*(extra-usual));
            }
        }
    }
}
