// Exploratory search over the field with 101 elements.
// Build with c++ -O3 -std=c++17 search.cpp -o search
// Run ./search 5 197 < weights.txt
// The proof and its exact finite checks are independent of this search.
#include <cstdlib>
#include <utility>
#include <iostream>
#include <vector>
#include <algorithm>
#include <string>
#include <map>
#include <sstream>
#include <random>
#include <cassert>
using namespace std;
constexpr int P=101;
int w[2][2]={{0,0},{0,1}};
mt19937 eng;
int rnd(){return int(eng()%(P-1))+1;}
int norm(int x){x%=P;return x<0?x+P:x;}
int inv(int a){for(int b=1;b<P;b++)if(norm(a*b)==1)return b;abort();}
struct Mat {
    int a[2][2]{};
    Mat operator*(const Mat& y) const{
        Mat r;
        for(int i:{0,1})for(int j:{0,1})r.a[i][j]=(a[i][0]*y.a[0][j]+a[i][1]*y.a[1][j])%P;
        return r;
    }
    bool zero() const {for(int i:{0,1})for(int j:{0,1})if(a[i][j])return false;return true;}
};
Mat one{{{1,0},{0,1}}};
int rank_mod(vector<int> a,int n){
    int m=a.size()/n,r=0;
    for(int i=0;i<n&&r<m;i++){
        int p=r;
        while(p<m&&!a[p*n+i])p++;
        if(p==m)continue;
        for(int j=i;j<n;j++)swap(a[p*n+j],a[r*n+j]);
        int d=inv(a[r*n+i]);
        for(int t=r+1;t<m;t++)if(int v=a[t*n+i]){
            v=norm(-v*d);
            for(int j=i;j<n;j++)a[t*n+j]=(a[t*n+j]+v*a[r*n+j])%P;
        }
        ++r;
    }
    return r;
}
struct Arrow {
    int s,t,b;
    Mat r;
    bool z;
};
// N counts arrows. D = 4N counts scalar entries of the arrow matrices.
int maxlen, N, D, total, filtered, found;
vector<Arrow> Q;
vector<int> H;
// The linear and quadratic data of a trace polynomial at a fixed point.
struct Jet {
    vector<int> grad,hess;
    Jet():grad(D),hess(D*D){}
};
map<int,Jet> piv;
string key;
// Differentiate the trace at one or two marked positions, then
// eliminate the gradient, transporting the Hessian in the same operations.
void record(const vector<int>& word) {
    int len=word.size();
    Jet v;
    for(int r=0;r<len;r++){
        Mat b=one;
        int a=word[r];
        for(int j=r+1;j<r+len;j++){
            int g=word[j%len];
            if(j<len&&!b.zero()){
                Mat c=one;
                for(int k=j+1;k<r+len;k++)c=c*Q[word[k%len]].r;
                if(!c.zero())for(int u:{0,1})for(int v0:{0,1})if(int x=b.a[u][v0])for(int i:{0,1})for(int l:{0,1})if(int y=c.a[l][i]){
                    int left=a*4+i*2+u,right=g*4+v0*2+l;
                    v.hess[D*left+right]+=x*y;
                    v.hess[D*right+left]+=x*y;
                }
            }
            b=b*Q[g].r;
            if(b.zero())break;
        }
        for(int i:{0,1})for(int j:{0,1})v.grad[a*4+i*2+j]+=b.a[j][i];
    }
    for(auto &x:v.grad)x=norm(x);
    for(int i=0;i<D;i++)if(v.grad[i]){
        if(piv.count(i)){
            const auto& p=piv.at(i);
            int fac=P-v.grad[i];
            for(int j=i;j<D;j++)v.grad[j]=(v.grad[j]+fac*p.grad[j])%P;
            for(int j=0;j<D*D;j++)v.hess[j]+=fac*p.hess[j];
        }else{
            int factor=inv(v.grad[i]);
            for(int j=i;j<D;j++)v.grad[j]=v.grad[j]*factor%P;
            for(auto &x:v.hess)x=norm(x)*factor%P;
            piv[i]=std::move(v);
            return;
        }
    }
    // A vanishing gradient gives a possible critical potential.
    // Accumulate a random linear combination of the resulting Hessians.
    int c=rnd();
    for(int i=0;i<D*D;i++) H[i]=(H[i]+norm(v.hess[i])*c)%P;
}
// Enumerate cycles in matrix order, choosing the least rotation.
// A word with three zero factors contributes no terms through order two.
void words(int len, vector<int> &p,int sum,int zeros){
    if(zeros>2)return;
    if(!len){
        if(sum!=-4||Q[p.front()].t!=Q[p.back()].s)return;
        for(int i=1;i<(int)p.size();i++){
            for(int j=0;j<(int)p.size();j++){
                int r=p[(i+j)%p.size()];
                if(r<p[j])return;
                if(r>p[j])break;
            }
        }
        record(p);
        return;
    }
    for(int g=p.empty()?0:p[0];g<N;g++){
        const auto& a=Q[g];
        if(!p.empty()&&Q[p.back()].s!=a.t)continue;
        p.push_back(g);
        words(len-1,p,sum+a.b,zeros+a.z);
        p.pop_back();
    }
}
// The stabilizer is scalar exactly when the infinitesimal orbit has rank 7.
bool schur(){
    vector<int> a(D*8);
    for(int j=0;j<N;j++){
        auto &b=Q[j];
        for(int i:{0,1})for(int l:{0,1})for(int m:{0,1}){
            int e=(j*4+i*2+l)*8;
            a[e+b.t*4+i*2+m]+=b.r.a[m][l];
            a[e+b.s*4+m*2+l]-=b.r.a[i][m];
        }
    }
    for(auto &v:a)v=norm(v);
    return rank_mod(a,8)==7;
}
void check(){
    total++;
    for(auto &a:Q){
        a.r=Mat{};
        for(int i:{0,1})for(int j:{0,1})if(w[a.t][i]-w[a.s][j]==a.b)a.r.a[i][j]=rnd();
        a.z=a.r.zero();
    }
    if(!schur())return;
    filtered++;
    H.assign(D*D,0);
    piv.clear();
    vector<int> word;
    for(int length=1;length<=maxlen;length++){
        words(length,word,0,0);
        int r=rank_mod(H,D);
        if(r==D-7){
            found++;
            cout<<N<<' '<<length<<' '<<key<<" | ";
            for(int j=0;j<N;j++){
                auto &a=Q[j];cout<<a.s<<a.t<<":"<<a.b<<" ";
            }
            cout<<" # "<<piv.size()<<'\n'<<flush;
            return;
        }
        assert(r<D-7);
    }
}
// Try both orientations of crossing arrows, once per multiset.
void orient(const vector<string> &v, int i=0){
    if(i==N){ check();return;}
    string a=v[i];
    int idx=stoi(a.substr(1));
    for(int j=0;j<=1;j++) {
        bool cross=(a[0]=='C');
        if(!cross&&j)break;
        int s=cross?j:(a[0]=='B');
        int t=cross?1-j:s;
        if(cross&&i&&v[i-1]==a&&Q[i-1].s>s)continue;
        Q[i].s=s;Q[i].t=t;Q[i].b=-idx-int(cross&&j);
        orient(v,i+1);
    }
}
int main(int argc,char**argv){
    if(argc>3){
        cerr<<"usage: search [max-length [seed]] < weights.txt\n";
        return 2;
    }
    maxlen=argc>1?stoi(argv[1]):5;
    if(maxlen<1 || maxlen>12){
        cerr<<"choose a maximum word length from 1 to 12\n";
        return 2;
    }
    eng.seed(argc>2?stoi(argv[2]):197);
    while(getline(cin,key)){
        istringstream f(key);string a;
        vector<string> vs;
        while(f>>a){
            if(a.size()<2 || a.size()>3 || string("ABC").find(a[0])==string::npos ||
               !(a.substr(1)=="-1" || (a.size()==2 && a[1]>='0' && a[1]<='5'))){
                cerr<<"bad arrow token: "<<a<<'\n';
                return 2;
            }
            vs.push_back(a);
        }
        if(vs.empty())continue;
        N=vs.size();D=4*N;
        Q.resize(N);
        orient(vs);
    }
    cerr<<"Tested "<<total<<", Schur "<<filtered<<", found "<<found<<'\n';
}
