package residual;

import java.util.*;
import static residual.Fit.*;
import static residual.Study.*;
import static java.lang.StrictMath.*;

/** Check the slope of held-out error at zero added weight.
 * A positive S is necessary for ANY positive scalar shrinkage to help. */
final class Direction {
    static void run(List<Mode> modes)throws Exception{
        try(var w=out("direction","file,f_mhz,n,cross,penalty,alpha_oracle,gain_oracle,hits,p")){
            for(var mode:modes){
                var rows=mode.axes().get(0).main();
                int k=rows.size(),n=0;
                for(var axis:mode.axes())for(var r:axis.main())n+=r.n();
                double[][] score=new double[GRID.length][k];
                double[] penalty=new double[GRID.length],s=new double[GRID.length];
                for(var axis:mode.axes()){
                    var m=axis.train().m();
                    double[] z=fit(m,basis(mode.rabi(),0,1),target(64));
                    for(int i=0;i<GRID.length;i++){
                        var v=fit(m,basis(mode.rabi(),GRID[i],1),target(64));
                        double[] delta=new double[N];
                        for(int j=0;j<P;j++)delta[j]=z[j]-v[j];
                        for(int j=0;j<k;j++){
                            var gram=axis.main().get(j).m();
                            double cross=0;
                            for(int a=0;a<P;a++)cross+=delta[a]*dot(gram[a],z);
                            score[i][j]+=cross;
                            penalty[i]+=loss(gram,delta);
                        }
                    }
                }
                for(int i=0;i<GRID.length;i++)for(double x:score[i])s[i]+=x;
                var rng=new Random(250172L);
                var hits=new int[GRID.length];var sign=new double[k];
                for(int b=0;b<19999;b++){
                    for(int j=0;j<k;j++)sign[j]=rng.nextBoolean()?1:-1;
                    for(int i=0;i<GRID.length;i++)if(dot(score[i],sign)>=s[i]-1e-10)hits[i]++;
                }
                for(int i=0;i<GRID.length;i++){
                    double alpha=max(0,min(1,s[i]/penalty[i]));
                    double oracle=(2*alpha*s[i]-alpha*alpha*penalty[i])/n;
                    w.printf("%s,%.3f,%d,%.13f,%.13f,%.9f,%.13f,%d,%.5f%n",
                            mode.file(),GRID[i],n,s[i]/n,penalty[i]/n,alpha,oracle,hits[i],(hits[i]+1.)/20000);
                }
            }
        }
    }
    public static void main(String[] args)throws Exception {
        Locale.setDefault(Locale.ROOT);
        run(data());
    }
}
