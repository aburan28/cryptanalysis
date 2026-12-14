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
constexpr int N=295, D=100;
using V=array<int,D>;
using Col=vector<int>;
int mask[N],inv[13];
V z[N],low[N];
struct Test {
    int d=-1;
    vector<V> weights;
    void setup(int scope,V *z){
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
Test cache[8192],nine[8192];

int score(const Col& v){
    int m=0;
    for(int p:v)m|=mask[p];
    if(cache[m].d<0)cache[m].setup(m,z);
    int bad=cache[m].cost(v);
    if(bad)return 1000+bad;
    int h=8-__builtin_popcount(m&7475),a=__builtin_popcount(m&716);
    if(h<2 && a>h)return 100;
    if(nine[m].d<0)nine[m].setup(m,low);
    int pen=nine[m].cost(v);
    if(!pen)return 0;
    return min(100,50+2*(pen-100));
}

int main(int argc,char**argv){
    assert(argc==4);
    mt19937 rand(stoi(argv[1]));
    for(int i=1;i<13;i++)for(int j=1;j<13;j++)if(i*j%13==1)inv[i]=j;
    Col cols[58];
    for(int i=0;i<N;i++){
        int j,check;
        cin>>mask[i]>>j;
        for(int k=0;k<45;k++)cin>>z[i][k];
        cin>>check;
        assert(check==mask[i]);
        for(int &x:low[i])cin>>x;
        assert(cin);
        cols[j].push_back(i);
    }
    int best=5800;
    int costs[58]={},total=0;
    for(int j=1;j<58;j++)total+=costs[j]=score(cols[j]);
    for(int it=0;it<stoi(argv[2])&&total;it++){
        int x=rand()%57+1,y=rand()%58;
        if(rand()%4)while(!costs[x])x=rand()%57+1;
        if(x==y)continue;
        int bits=mask[cols[x][rand()%cols[x].size()]],last=0;
        while(last!=bits){
            last=bits;
            for(int j:{x,y})for(int p:cols[j])if(mask[p]&bits)bits|=mask[p];
        }
        Col a,b;
        for(int p:cols[x])((bits&mask[p])?b:a).push_back(p);
        for(int p:cols[y])((bits&mask[p])?a:b).push_back(p);
        if(!y){
            int scope=0;
            for(int p:b)scope|=mask[p];
            if(scope!=8191)continue;
        }
        int ca=score(a),cb=y?score(b):0,delta=ca+cb-costs[x]-costs[y];
        double temp=0.4+17*pow(1.-(it%250000)/250000.,3);
        if(delta>0&&double(rand())/rand.max()>=exp(-delta/temp))continue;
        total+=delta;
        cols[x]=a;cols[y]=b;costs[x]=ca;costs[y]=cb;
        if(total<best+1000){
            int real=0;
            for(int a:costs)real+=a>100?6000:(a?100:0);
            if(real>=best)continue;
            best=real;
            ofstream out(argv[3]);
            for(int j=0;j<58;j++){
                out<<int(costs[j]>0);
                for(int p:cols[j])out<<' '<<p;
                out<<'\n';
            }
            if(best<5200)cout<<it<<' '<<best<<endl;
        }
    }
    cout<<"best "<<best<<endl;
}
