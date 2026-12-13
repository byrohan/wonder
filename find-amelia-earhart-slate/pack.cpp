// Exhaustive maximin over one, two or three equal-size squares.
// Each state is a multiset of rectangular sets of candidate centres.
// Per-model maxima on child rectangles bound every descendant.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <iomanip>
#include <vector>
using namespace std;
using Plan=array<int,3>;
struct Box {
    int x,u,y,v,a=-1,b=-1;
    int size()const{return (u-x+1)*(v-y+1);}
};
struct State {Plan plan;double score;};
int count_models,nx,ny,side,k,dim;
vector<Box> tree;
vector<double> data0,features;
double incumbent;
Plan saved;
uint64_t visits;

int build(int x,int u,int y,int v){
    int t=tree.size();
    tree.push_back({x,u,y,v});
    if(x!=u||y!=v){
        int a,b;
        if(u-x>=v-y){
            int m=(u+x)/2;
            a=build(x,m,y,v);b=build(m+1,u,y,v);
        }else{
            int m=(v+y)/2;
            a=build(x,u,y,m);b=build(x,u,m+1,v);
        }
        tree[t].a=a;tree[t].b=b;
    }
    return t;
}

bool possible(Plan ids){
    for(int j=1;j<k;++j)for(int h=0;h<j;++h){
        Box p=tree[ids[j]],q=tree[ids[h]];
        if(max({p.u-q.x,q.u-p.x,p.v-q.y,q.v-p.y})<side)return false;
    }
    return true;
}

double bound(Plan ids){
    const double* a=features.data()+dim*ids[0];
    const double* b=features.data()+dim*ids[1];
    const double* c=features.data()+dim*ids[2];
    double result=1.e100;
    for(int j=0;j<dim;++j){
        double val=a[j]+(k>=2?b[j]:0.)+(k>=3?c[j]:0.);
        if(val<=incumbent)return val;
        result=min(result,val);
    }
    return result;
}

void visit(Plan ids,double score){
    ++visits;
    if(score<=incumbent)return;
    int cur=0;
    for(int i=1;i<k;++i)if(tree[ids[i]].size()>tree[ids[cur]].size())cur=i;
    Box p=tree[ids[cur]];
    if(p.a<0){
        saved=ids;incumbent=score;return;
    }
    // Split all identical copies of this rectangle at once. Distinct
    // rectangles in a state are disjoint sets of candidate centres.
    int n=0;
    for(int j=0;j<k;++j)n+=(ids[j]==ids[cur]);
    State next[4];
    int count=0;
    for(int m=0;m<=n;++m){
        Plan t=ids;
        int l=0;
        for(int j=0;j<k;++j)if(ids[j]==ids[cur])t[j]=(l++<m?p.a:p.b);
        if(!possible(t))continue;
        double h=bound(t);
        if(h>incumbent)next[count++]={t,h};
    }
    for(int j=0;j<count;++j){
        for(int h=j+1;h<count;++h)
            if(next[j].score<next[h].score)swap(next[j],next[h]);
        if(next[j].score>incumbent)visit(next[j].plan,next[j].score);
    }
}

double solve(){
    int i=int(tree.size());
    while(i-->0){
        Box p=tree[i];
        if(p.a<0)continue;
        for(int d=0;d<dim;++d)
            features[i*dim+d]=max(features[p.a*dim+d],features[p.b*dim+d]);
    }
    incumbent=-1.;visits=0;
    Plan p{0,0,0};
    visit(p,bound(p));
    assert(incumbent>0.);
    cout<<setprecision(17)<<incumbent<<" "<<visits;
    for(int j=0;j<k;++j)cout<<" "<<tree[saved[j]].x<<" "<<tree[saved[j]].y;
    cout<<endl;
    return incumbent;
}
int main(int argc,char** argv){
    if(argc!=6)return 1;
    count_models=atoi(argv[1]);nx=atoi(argv[2]);ny=atoi(argv[3]);
    side=atoi(argv[4]);k=atoi(argv[5]);
    assert(k>=1&&k<=3&&side>0&&ny>0&&nx>0&&count_models>0);
    data0.resize(nx*ny*count_models);
    cin.read((char*)data0.data(),sizeof(double)*data0.size());
    if(!cin)return 2;
    build(0,nx-1,0,ny-1);
    vector<int> leaves;
    for(int i=0;i<int(tree.size());++i)if(tree[i].a<0)leaves.push_back(i);
    dim=1;
    features.resize(tree.size());
    vector<double> best;
    for(int j=0;j<count_models;++j){
        for(int i:leaves)features[i]=data0[(j*nx+tree[i].x)*ny+tree[i].y];
        best.push_back(solve());
    }
    dim=count_models;
    features.resize(tree.size()*dim);
    for(int i:leaves)for(int j=0;j<dim;++j)
        features[i*dim+j]=data0[(j*nx+tree[i].x)*ny+tree[i].y]/best[j];
    solve();
}
