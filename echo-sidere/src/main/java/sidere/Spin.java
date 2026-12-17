package sidere;

import java.io.PrintWriter;
import java.nio.file.*;
import java.time.LocalDate;
import java.util.*;

import static java.lang.StrictMath.*;

/** Quadratures published by Cane et al., arXiv:physics/0309070v2, Table I. */
public final class Spin {
    private Spin() {}
    record Observation(String date, double phase, double x, double sx, double y, double sy) {}
    record Fit(double[] beta, double[] se, double chi2) {}
    private static final String[] MODELS={"0","K","S","M","KS","KM","SM","KSM"};

    // In (sin, cos) order K is fixed. S is a mean solar day, M its upper sideband.
    static double[] row(String model, double phase, int i) {
        if (model.equals("0")) return new double[0];
        double[] v = new double[2*model.length()];
        for (int j=0;j<model.length();j++) {
            double t = phase * switch (model.charAt(j)) {
                case 'K' -> 0; case 'S' -> -1; case 'M' -> 1;
                default -> throw new IllegalArgumentException(model);
            };
            v[2*j] = i==0 ? cos(t) : sin(t);
            v[2*j+1] = i==0 ? -sin(t) : cos(t);
        }
        return v;
    }

    static double dot(double[] x, double[] y) {
        double out=0;
        for(int j=0;j<x.length;j++) out+=x[j]*y[j];
        return out;
    }

    /** Small weighted system. The right part of a stores the inverse normal matrix and estimates. */
    static Fit fit(List<Observation> obs, String model, int omit, int signMask) {
        int n = row(model,0,0).length;
        double[][] a = new double[n][2*n+1];
        for (int j=0;j<n;j++) a[j][n+j]=1;
        for (int r=0;r<obs.size();r++) if (r!=omit) {
            Observation o=obs.get(r);
            double sign = ((signMask>>r)&1)==0 ? 1 : -1;
            for (int i=0;i<2;i++) {
                double[] v=row(model,o.phase,i);
                double freq=(i==0?o.x:o.y)*sign, sigma=i==0?o.sx:o.sy;
                for (int j=0;j<n;j++) {
                    double w=v[j]/(sigma*sigma);
                    for (int k=0;k<n;k++) a[j][k]+=w*v[k];
                    a[j][2*n]+=w*freq;
                }
            }
        }
        for (int j=0;j<n;j++) {
            int k=j;
            for (int p=j+1;p<n;p++) if(abs(a[p][j])>abs(a[k][j])) k=p;
            double[] tmp=a[k]; a[k]=a[j]; a[j]=tmp;
            double d=a[j][j];
            if (abs(d)<1e-14) throw new ArithmeticException("Singular fit");
            for (int p=j;p<=2*n;p++) a[j][p]/=d;
            for (int p=0;p<n;p++) if(p!=j) {
                double m=a[p][j];
                for (int q=j;q<=2*n;q++) a[p][q]-=m*a[j][q];
            }
        }
        double[] beta=new double[n], se=new double[n];
        for (int j=0;j<n;j++) {
            beta[j]=a[j][2*n];
            se[j]=sqrt(a[j][n+j]);
        }
        double rss=0;
        for (int r=0;r<obs.size();r++) if (r!=omit) {
            Observation o=obs.get(r);
            double sign = ((signMask>>r)&1)==0 ? 1 : -1;
            double u=(sign*o.x-dot(beta,row(model,o.phase,0)))/o.sx;
            double v=(sign*o.y-dot(beta,row(model,o.phase,1)))/o.sy;
            rss+=u*u+v*v;
        }
        return new Fit(beta,se,rss);
    }

    public static void run() throws Exception {
        List<Observation> obs=new ArrayList<>();
        for (String line:Files.readAllLines(Path.of("data/spin.csv")).subList(1,5)) {
            String[] p=line.split(",");
            long days=LocalDate.parse(p[0]).toEpochDay()-LocalDate.of(2000,3,20).toEpochDay();
            obs.add(new Observation(p[0],2*PI*days/365.2422,
                    Double.parseDouble(p[1]),Double.parseDouble(p[2]),
                    Double.parseDouble(p[3]),Double.parseDouble(p[4])));
        }
        Files.createDirectories(Path.of("results"));
        Ill.run();
        Map<String,Double> q=new HashMap<>();
        try (PrintWriter summary=new PrintWriter("results/spin_models.csv");
             PrintWriter coefs=new PrintWriter("results/spin_fit.csv");
             PrintWriter loo=new PrintWriter("results/spin_holdout.csv");
             PrintWriter tests=new PrintWriter("results/spin_tests.csv")) {
            summary.println("model,dof,chi2,loo_rms_normalized");
            coefs.println("model,term,x_nhz,se_x_nhz,y_nhz,se_y_nhz");
            loo.println("model,excluded,phase_degrees,predicted_x_nhz,predicted_y_nhz,normalized_sse");
            tests.println("base,full,delta_chi2,added_df,p_gaussian,p_bonferroni_three,p_sign_flip");
            for (String model:MODELS) {
                Fit f=fit(obs,model,-1,0);
                q.put(model,f.chi2);
                for(int j=0;j<f.beta.length;j+=2) coefs.printf(Locale.ROOT,"%s,%c,%.9f,%.9f,%.9f,%.9f%n",
                        model,model.charAt(j/2),f.beta[j],f.se[j],f.beta[j+1],f.se[j+1]);
                double score=0;
                for (int r=0;r<obs.size();r++) {
                    Observation o=obs.get(r);
                    double[] b=fit(obs,model,r,0).beta;
                    double x=dot(b,row(model,o.phase,0)), y=dot(b,row(model,o.phase,1));
                    double dx=(x-o.x)/o.sx, dy=(y-o.y)/o.sy;
                    score+=dx*dx+dy*dy;
                    loo.printf(Locale.ROOT,"%s,%s,%.9f,%.9f,%.9f,%.9f%n",model,o.date,
                            toDegrees(o.phase),x,y,dx*dx+dy*dy);
                }
                summary.printf(Locale.ROOT,"%s,%d,%.9f,%.9f%n",model,2*obs.size()-f.beta.length,
                        f.chi2,sqrt(score/(2*obs.size())));
            }
            for (String pair:new String[]{"0 K","0 S","0 M","S KS","K KS","SM KSM","K KSM"}) {
                String[] p=pair.split(" ");
                String base=p[0],full=p[1];
                double delta=q.get(base)-q.get(full);
                int df=full.equals("KSM") && base.equals("K") ? 4:2;
                double prob=exp(-delta/2)*(df==2 ? 1 : 1+delta/2);
                tests.printf(Locale.ROOT,"%s,%s,%.9f,%d,%.9f,",base,full,delta,df,prob);
                if (base.equals("0")) {
                    int ge=0;
                    for(int mask=0;mask<16;mask++)
                        if(fit(obs,full,-1,mask).chi2<=q.get(full)+1e-10) ge++;
                    tests.printf(Locale.ROOT,"%.9f,%.9f%n",min(1,3*prob),ge/16.);
                } else tests.println(",");
            }
        }
    }
}
