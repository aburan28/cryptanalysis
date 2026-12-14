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
long long counts[8192];
vector<int> cand[13];
void extend(int s,Col &v,int start){
    if(cache[s].d<0)cache[s].setup(s);
    if(cache[s].cost(v))return;
    counts[s]++;
    cout<<s;
    for(int p:v)cout<<' '<<p;
    cout<<'\n';
    for(int i=start;i<13;i++)if(!(L>>i&1)){
        int k=0;
        for(int p:v)k+=mask[p]>>i&1;
        if(k==1)extend(s|(1<<i),v,i+1);
        if(!k)for(int p:cand[i])if(!(mask[p]&s)){
            v.push_back(p);
            extend(s|(1<<i),v,i+1);
            v.pop_back();
        }
    }
}
#include <sstream>
int main(int argc,char**argv){
    for(int i=1;i<13;i++)for(int j=1;j<13;j++)if(i*j%13==1)inv[i]=j;
    for(int p=0;p<N;p++){
        cin>>mask[p];
        for(int &x:z[p])cin>>x;
        assert(cin);
        for(int i=0;i<13;i++)if(mask[p]>>i&1)cand[i].push_back(p);
    }
    for(int t=-1;t<13;t++)if(t<0||(L>>t&1)){
        int scope=t<0?L:L^(1<<t);
        ifstream f(string(argv[1])+"/"+to_string(scope));
        string line;
        while(getline(f,line)&&f.peek()!=EOF){
            istringstream is(line);
            Col v;
            int p;
            while(is>>p)v.push_back(p);
            extend(scope,v,0);
        }
        for(int i=0;i<8192;i++)if((i&L)==scope&&counts[i])
            cerr<<t<<" "<<(i^scope)<<" "<<counts[i]<<endl;
    }
}
