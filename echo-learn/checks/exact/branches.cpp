// Exact projective joint probabilities in a sector of fixed Hamming weight.
#include <array>
#include <cassert>
#include <cmath>
#include <complex>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>
#include <omp.h>
using namespace std;
using Z=complex<double>;
// CLASSICAL=1 uses dephasing after each layer, CLASSICAL=2 the SEP averages.
#ifndef CLASSICAL
#define CLASSICAL 0
#endif
using Scalar=conditional_t<CLASSICAL==0,Z,double>;
using State=vector<Scalar>;
constexpr const char *tag=CLASSICAL==0?"q":(CLASSICAL==1?"dephased":"sep");
struct Bond {
    vector<int> z, o, a, b;
};
struct Gate {
    int j;
    Z zz,aa,ab,ba,bb,oo;
    void apply(State &x,const Bond &bond) const {
#if CLASSICAL
        double stay=CLASSICAL==1?norm(aa):0.5,flip=CLASSICAL==1?norm(ab):0.5;
        for (int k=0;k<(int)bond.a.size();++k) {
            int i=bond.a[k],j=bond.b[k];
            auto a=x[i],b=x[j];
            x[i]=stay*a+flip*b;
            x[j]=flip*a+stay*b;
        }
#else
        for (int r:bond.z) x[r]*=zz;
        for (int r:bond.o) x[r]*=oo;
        for (int k=0;k<(int)bond.a.size();++k) {
            int i=bond.a[k],j=bond.b[k];
            auto a=x[i],b=x[j];
            x[i]=aa*a+ab*b;
            x[j]=ba*a+bb*b;
        }
#endif
    }
};
struct Step {
    vector<int> sites;
    vector<Gate> gates;
    vector<unsigned char> outcomes;
    void index(const vector<int>& states) {
        outcomes.clear();
        for (auto s:states) {
            int y=0,bit=1;
            for(int j:sites) {if(s&(1<<j)) y|=bit; bit*=2;}
            outcomes.push_back(y);
        }
    }
};
struct Circuit {
    array<Bond,17> bonds;
    vector<Step> steps;
    vector<double> prob;
    int n;
    Circuit(int Q): prob(1<<20) {
        vector<int> states, ids(1<<18,-1);
        for (int s=0;s<(1<<18);s++) if (__builtin_popcount(s)==Q) {
            ids[s]=states.size(); states.push_back(s);
        }
        n=states.size();
        for(int j=0;j<17;j++) {
            Bond &p=bonds[j];
            for(int k=0;k<n;k++) {
                int s=states[k];
                switch ((s>>j)&3) {
                    case 0: p.z.push_back(k); break;
                    case 3: p.o.push_back(k); break;
                    case 2: p.a.push_back(k); p.b.push_back(ids[s^(3<<j)]); break;
                }
            }
        }
        ifstream in("circuit.txt"); in.exceptions(ios::badbit|ios::failbit);
        Step step;
        int m=0;
        for (int t=0;t<17;t++) {
            int a,b; in >> a >> b;
            for (int k=0;k<b;k++) {
                int j; in>>j; step.sites.push_back(j); m++;
            }
            for (int k=0;k<a;k++) {
                Gate g;
                in>>g.j;
                for (auto z:{&g.zz,&g.aa,&g.ab,&g.ba,&g.bb,&g.oo}) {
                    double r,i; in>>r>>i; *z=Z(r,i);
                }
                // On layer 15 neither remaining bond overlaps sites measured on 14.
                if (t==15) assert(g.j==1||g.j==13);
                step.gates.push_back(g);
            }
            if ((b && t<14) || t==15) {
                step.index(states);
                steps.push_back(move(step)); step=Step();
            }
        }
        assert(m==20 && steps.back().sites==vector<int>({6,11,15,0,2,13}) && step.gates.empty());
    }
    void traverse(int d,State& x,int prefix,int count) {
        auto &step=steps[d];
        for (auto &g:step.gates) g.apply(x,bonds[g.j]);
        if (d+1==(int)steps.size()) {
            array<double,64> sums={};
            for (int k=0;k<n;k++) sums[step.outcomes[k]]+=
#if CLASSICAL
                x[k];
#else
                norm(x[k]);
#endif
            for(int y=0;y<64;y++) prob[prefix+(y<<count)]=sums[y];
            return;
        }
        int w=step.sites.size();
        for (int y=0;y<(1<<w);y++) {
            int next=prefix+(y<<count);
            if (count+w==6) {
                #pragma omp task firstprivate(next,d,w,count,y) shared(x,step)
                {
                    State child(n);
                    for(int k=0;k<n;k++) if(step.outcomes[k]==y) child[k]=x[k];
                    traverse(d+1,child,next,count+w);
                }
            } else {
                State child(n);
                for(int k=0;k<n;k++) if(step.outcomes[k]==y) child[k]=x[k];
                traverse(d+1,child,next,count+w);
            }
        }
        #pragma omp taskwait
    }
    void run(int q) {
        State x(n,CLASSICAL?1./n:1./sqrt(n));
        #pragma omp parallel
        {
            #pragma omp single
            traverse(0,x,0,0);
        }
        long double s=accumulate(prob.begin(),prob.end(),0.L);
        assert(abs(s-1)<1e-10);
        cout<<setprecision(18)<<q<<" total "<<s<<" finished at "<<omp_get_wtime()<<endl;
        ofstream out(tag+to_string(q)+".bin",ios::binary);
        out.exceptions(ios::badbit|ios::failbit);
        out.write(reinterpret_cast<const char*>(prob.data()),prob.size()*sizeof(double));
    }
};
int main(){
    cout<<"Start at "<<omp_get_wtime()<<endl;
    for(int q:{9,10}) Circuit(q).run(q);
}
