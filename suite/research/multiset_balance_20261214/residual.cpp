// Enumerate residual proper columns after fixing a family of disjoint covers.
constexpr int D=45;
#include "../multiset_packing_20261214/restricted.hpp"
#include <sstream>
Col available[13],path;
long long count[8192],trials[8192];
void walk(int s,int todo,int met){
    if(!todo){
        if(met!=3)return;
        trials[s]++;
        if(cache[s].cost(path))return;
        count[s]++;
        if(count[s]<=1000000){
            cout<<s;
            for(int p:path)cout<<' '<<p;
            cout<<'\n';
        }
        return;
    }
    int t=__builtin_ctz(todo);
    for(int p:available[t]){
        int r=mask[p];
        if(r&~todo)continue;
        path.push_back(p);
        walk(s,todo^r,met|(__builtin_popcount(r&4130)>=2?1:0)|(__builtin_popcount(r&2320)>=2?2:0));
        path.pop_back();
    }
}
int main(int argc,char **argv){
    assert(argc>=5);
    ifstream raw(argv[1]),in(argv[2]);
    for(int i=1;i<13;i++)for(int j=1;j<13;j++)if(i*j%13==1)inv[i]=j;
    bool used[N]={};
    for(int i=0;i<stoi(argv[3]);i++){
        string line;
        getline(in,line);
        istringstream a(line);
        int p;
        a>>p;
        while(a>>p)used[p]=true;
    }
    for(int p=0;p<N;p++){
        int dummy;
        raw>>mask[p]>>dummy;
        for(int &v:z[p])raw>>v;
        assert(raw);
        if(used[p])continue;
        for(int t=0;t<13;t++)if(mask[p]>>t&1)available[t].push_back(p);
    }
    for(int j=4;j<argc;j++){
        int s=stoi(argv[j]);
        cache[s].setup(s);
        walk(s,s,0);
        cerr<<s<<" "<<trials[s]<<" "<<count[s]<<endl;
    }
}
