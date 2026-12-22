#include <algorithm>
#include <cmath>
#include <numeric>
#include <vector>
#include <utility>

namespace {
struct Block {
    int a,c,nt=0,nc=0;
    std::vector<std::pair<int,int>> owners;
    Block(int a_,int c_):a(a_),c(c_) {}
};
struct Plan {
    int n,nt=0,nc=0;
    const int* x;
    std::vector<Block> blocks;
    std::vector<int> last;
    Plan(int size,int ne,const int* arm,const double* cens,const int* ids,const double* time):
        n(size),x(arm),last(n,0) {
        int a=0;
        for(int i=0;i<n;++i){
            if((x[i]!=0 && x[i]!=1)||!std::isfinite(cens[i])||cens[i]<0) throw 1;
            a+=x[i];
        }
        for(int j=0;j<ne;++j)
            if(ids[j]<1||ids[j]>n||!std::isfinite(time[j])||time[j]<0||time[j]>cens[ids[j]-1]) throw 2;
        int c=n-a;
        std::vector<int> exit(n),ev(ne),where(n,-1),which(n,-1);
        std::iota(exit.begin(),exit.end(),0);
        std::iota(ev.begin(),ev.end(),0);
        std::sort(exit.begin(),exit.end(),[&](int i,int j){return cens[i]<cens[j];});
        std::sort(ev.begin(),ev.end(),[&](int i,int j){return time[i]<time[j];});
        int t=0;
        for(int j:ev){

            while(t<n && cens[exit[t]]<time[j]){
                int i=exit[t++]; last[i]=int(blocks.size()); a-=x[i]; c-=1-x[i];
            }
            if(!a||!c) break;
            if(blocks.empty()||blocks.back().a!=a||blocks.back().c!=c) blocks.emplace_back(a,c);
            int k=int(blocks.size())-1,i=ids[j]-1;
            Block& g=blocks[k];
            if(which[i]!=k){which[i]=k;where[i]=int(g.owners.size());g.owners.emplace_back(i,0);}
            g.owners[where[i]].second++;
            g.nt+=x[i];g.nc+=1-x[i];nt+=x[i];nc+=1-x[i];
        }
        while(t<n) last[exit[t++]]=int(blocks.size());
    }
    void grid(int N,const double* bs,double* U,double* V,bool scale) const {
        std::vector<double> own(n),treat(blocks.size()+1),control(blocks.size()+1);
        for(int l=0;l<N;++l){
            double b=bs[l];
            if(!std::isfinite(b)||std::abs(b)>600.01) throw 3;
            double e=std::exp(b),u=0,ss=0;

            double w=scale && ((b>300&&!nc)||(b< -300&&!nt)) ? std::exp(std::abs(b)) : 1.;
            std::fill(own.begin(),own.end(),0.);
            int k=0;
            for(const auto& g:blocks){
                double den=g.c+g.a*e,p=g.a*e/den,q=g.c/den;
                double pq=(p*q)*w*(g.nt+g.nc);
                double qw=q*w,pw=p*w;
                u+=g.nt*qw-g.nc*pw;
                treat[k+1]=treat[k]+pq/g.a;
                control[k+1]=control[k]+pq/g.c;
                for(const auto& y:g.owners) own[y.first]+=y.second*(x[y.first]?qw:-pw);
                ++k;
            }
            for(int i=0;i<n;++i){
                double wi=own[i]+(x[i]?-treat[last[i]]:control[last[i]]);
                ss+=wi*wi;
            }
            U[l]=u;V[l]=ss;
        }
    }
    void deletions(double start,double* out) const {
        std::vector<int> y(blocks.size());
        std::vector<std::vector<std::pair<int,int>>> bysubject(n);
        for(int k=0;k<int(blocks.size());++k)
            for(const auto& z:blocks[k].owners) bysubject[z.first].emplace_back(k,z.second);
        struct Reduced {int a,c,t,v;};
        std::vector<Reduced> red;red.reserve(blocks.size());
        for(int i=0;i<n;++i){
            out[i]=1.e100;
            for(auto z:bysubject[i]) y[z.first]=z.second;
            int n1=0,n0=0;
            red.clear();
            for(int k=0;k<int(blocks.size());++k){
                const auto& g=blocks[k];
                int a=g.a-(k<last[i]&&x[i]),c=g.c-(k<last[i]&&!x[i]);
                if(!a||!c)continue;
                int t=g.nt-x[i]*y[k],v=g.nc-(1-x[i])*y[k];
                if(t+v){red.push_back({a,c,t,v});n1+=t;n0+=v;}
            }
            for(auto z:bysubject[i]) y[z.first]=0;
            if(!n1||!n0) continue;
            double b=start;
            for(int iter=1;iter<=100;++iter){
                double e=std::exp(b),u=0,info=0;
                for(const auto& g:red){
                    double den=g.c+g.a*e,p=g.a*e/den,q=g.c/den;
                    u+=g.t*q-g.v*p;info+=(g.t+g.v)*p*q;
                }
                if(!(info>0)) break;
                double step=u/info;
                if(!std::isfinite(step)) break;
                step=std::max(-2.,std::min(2.,step));b+=step;
                if(std::abs(b)>30) break;
                if(std::abs(step)<1e-10 || (iter==100&&std::abs(step)<=1e-6)){out[i]=b;break;}
            }
        }
    }
};
}
extern "C" void gap4_native(int *n,int *ne,int *x,double *cens,int *id,double *time,
    int *nb,double *b,int *mode,double *u,double *v,int *status){
    *status=0;
    try{
        if(*n<1||*ne<0||*nb<1)throw 4;
        Plan p(*n,*ne,x,cens,id,time);
        if(*mode==2)p.deletions(b[0],u);
        else p.grid(*nb,b,u,v,*mode==1);
    }catch(int err){*status=err;}catch(...){*status=99;}
}
