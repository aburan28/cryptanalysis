// Kempe exchanges on intersecting incidence masks.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <fstream>
#include <iostream>
#include <random>
#include <vector>
using namespace std;
constexpr int N=295, D=45;
using V=array<int,D>;
using Col=vector<int>;
int mask[N],inv[13];
V z[N];
struct Test {
    int d=-1;
    vector<V> weights;
    void setup(int scope){
        V piv[D]{};
        for(int p=0;p<N;p++)if(!(scope&mask[p])){
            V a=z[p];
            for(int j=0;j<D;j++){
                int c=a[j]%13;
                if(!c)continue;
                if(!piv[j][j]){
                    for(int k=j;k<D;k++)piv[j][k]=a[k]*inv[c]%13;
                    break;
                }
                for(int k=j+1;k<D;k++)a[k]+=(13-c)*piv[j][k];
            }
        }
        d=0;
        for(int j=0;j<D;j++)if(!piv[j][j])d++;
        if(!d)return;
        weights.resize(N);
        for(int p=0;p<N;p++)if(scope&mask[p]){
            V a=z[p];
            int r=0;
            for(int j=0;j<D;j++){
                int c=a[j]%13;
                if(!piv[j][j])weights[p][r++]=c;
                else if(c)for(int k=j+1;k<D;k++)a[k]+=(13-c)*piv[j][k];
            }
        }
    }
    int cost(const Col &v)const{
        if(!d)return 0;
        int a[D][14]{};
        for(int j=0;j<int(v.size());j++)for(int i=0;i<d;i++)a[i][j]=weights[v[j]][i];
        int h=0,cols=v.size();
        for(int j=0;j<cols;j++){
            int i=h;
            while(i<d&&!a[i][j])i++;
            if(i==d)continue;
            swap(a[h],a[i]);
            for(i=0;i<d;i++)if(i!=h&&a[i][j]){
                int c=13-a[i][j]*inv[a[h][j]]%13;
                for(int k=j;k<cols;k++)a[i][k]=(a[i][k]+c*a[h][k])%13;
            }
            h++;
        }
        // A singleton row in reduced echelon form forces a zero.
        int bad=0;
        for(int i=0;i<h;i++){
            int nz=0;
            for(int j=0;j<cols;j++)nz+=a[i][j]!=0;
            bad+=nz==1;
        }
        return bad?100+10*bad+max(0,d-cols):0;
    }
};
Test cache[8192];



constexpr int L=7475;
int base,extra;
Col cand[13],support;
long long hits[8192],trials;
void visit(int s,int next){
    Test &t=cache[s];
    if(t.d<0)t.setup(s);
    if(t.cost(support))return;
    hits[s]++;
    if(__builtin_popcount(s&716)>=4){
        cout<<s;
        for(int p:support)cout<<' '<<p;
        cout<<'\n';
    }
    for(int i=next;i<13;i++)if(!(s>>i&1) && (extra==128 || i!=7)){
        int k=0;
        for(int p:support)k+=mask[p]>>i&1;
        if(k==1)visit(s|(1<<i),i+1);
        if(!k)for(int p:cand[i])if(!(mask[p]&s)){
            support.push_back(p);
            visit(s|(1<<i),i+1);
            support.pop_back();
        }
    }
}

// Quotient by the selected large columns. On any four residual rows,
// two further columns with nonzero heights must be proportional, or both zero.
using Block=array<unsigned short,64>;
Block tail[D];
int lefts[32],rights[32],nl,nr,keys[65536];
int classes[28561];
void finish(){
    int k=0;
    for(int p:support)k+=!!(mask[p]&extra);
    if(k>1)return;
    const Test &t=cache[base];
    int m=support.size(),h=0;
    int pivot[10],reduced[D][10]{};
    int sig[64]{},count=0;
    for(int i=0;i<t.d && count<4;i++){
        int row[10]{};
        for(int j=0;j<m;j++)row[j]=t.weights[support[j]][i];
        int factors[10]{};
        for(int l=0;l<h;l++){
            int f=(13-row[pivot[l]]%13)%13;
            factors[l]=f;
            for(int j=0;j<m;j++)row[j]+=f*reduced[l][j];
        }
        int j=0;
        while(j<m&&row[j]%13==0)j++;
        if(j<m){
            pivot[h]=j;
            int f=inv[row[j]%13];
            for(int u=0;u<m;u++)reduced[h][u]=row[u]*f%13;
            // Materialize tail for pivot only if later residuals need it.
            Block temp=tail[i];
            for(int l=0;l<h;l++)for(int u=0;u<64;u++)
                temp[u]+=factors[l]*tail[D-1-l][u];
            for(int u=0;u<64;u++)tail[D-1-h][u]=temp[u]*f%13;
            h++;
        }else{
            Block temp=tail[i];
            for(int l=0;l<h;l++)for(int u=0;u<64;u++)
                temp[u]+=factors[l]*tail[D-1-l][u];
            for(int u=0;u<64;u++)sig[u]=13*sig[u]+temp[u]%13;
            count++;
        }
    }
    for(int j=0;j<nl;j++)keys[classes[sig[j]]]|=1<<j;
    for(int j=0;j<(k?1:nr);j++){
        int bits=keys[k?0:classes[sig[j+32]]];
        if(!bits)continue;
        if(!k)support.push_back(rights[j]);
        for(;bits;bits&=bits-1){
            support.push_back(lefts[__builtin_ctz(bits)]);
            trials++;
            visit(base,0);
            support.pop_back();
        }
        if(!k)support.pop_back();
    }
    for(int j=0;j<nl;j++)keys[classes[sig[j]]]=0;
}
void walk(int todo,int met){
    if(!todo){
        if(met==3)finish();
        return;
    }
    for(int p:cand[__builtin_ctz(todo)]){
        int z=mask[p]&L;
        if(z&~todo)continue;
        support.push_back(p);
        walk(todo^z,met|(__builtin_popcount(z&4130)>=2?1:0)|(__builtin_popcount(z&2320)>=2?2:0));
        support.pop_back();
    }
}
int main(int argc,char**argv){
    assert(argc==3);
    int bit=stoi(argv[1]);
    extra=stoi(argv[2]);
    base=L|bit|extra;
    for(int i=1;i<13;i++)for(int j=1;j<13;j++)if(i*j%13==1)inv[i]=j;
    for(int i=0;i<28561;i++){
        int k=1;
        for(int v=i;v;v/=13)if(v%13)k=inv[v%13];
        for(int v=i,u=1;u<28561;v/=13,u*=13)classes[i]=13*classes[i]+v%13*k%13;
    }
    for(int i=0;i<N;i++){
        int unused;
        cin>>mask[i]>>unused;
        for(int &v:z[i])cin>>v;
        assert(cin);
        for(int j=0;j<13;j++)if(mask[i]>>j&1)cand[j].push_back(i);
        if(mask[i]&L)continue;
        if(mask[i]&bit)lefts[nl++]=i;
        if(mask[i]&extra)rights[nr++]=i;
    }
    Test &t=cache[base];
    t.setup(base);
    mt19937 rng(783);
    for(int i=0;i<t.d;i++)for(int j=0;j<t.d;j++)if(i!=j){
        int mul=rng()%13;
        for(auto &w:t.weights)w[i]=(w[i]+mul*w[j])%13;
    }
    assert(nl<=32 && nr<=32 && t.d<=D-10);
    for(int i=0;i<t.d;i++){
        for(int j=0;j<nl;j++)tail[i][j]=t.weights[lefts[j]][i];
        for(int j=0;j<nr;j++)tail[i][j+32]=t.weights[rights[j]][i];
    }
    walk(L,0);
    cerr<<base<<" checks "<<t.d<<" trials "<<trials<<endl;
    for(int i=0;i<8192;i++)if(hits[i])cerr<<(i&716)<<" "<<hits[i]<<endl;
}
