// Exhaustive necessary tests for the incidence algebra of a finite poset.
// Compile with clang++ -std=c++17 -O3 -ftrapv poset_search.cpp -o poset_search
// Run ./poset_search 11 > output11.txt (the optional second argument
// disables the tests with nonconstant weights). Keep assertions enabled.
// Use only sizes 4 through 12 and 32-bit int, 64-bit long long.
// Output is n, first Betti number, then n strict predecessor masks.
// Only the last row of the summary on standard error is for the target size.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;
using ll=long long;
constexpr int Max=12, Bound=66, P=1000003;
static int n, downset[Max], upset[Max], edge[Max][Max];
static ll countAll[Max+1],conn[Max+1],loops[Max+1],pass[Max+1],passA[Max+1];
static int a[Max][Max],b[Max][Max],work[Max][Max];
static bool doWeights=true;
inline int power(int a,ll n) {
    int r=1;
    while(n>0) { if(n&1)r=ll(r)*a%P; a=ll(a)*a%P; n>>=1; }
    return r;
}
inline int low(int i){ return __builtin_ctz(i); }
inline int start(int i){return 31-__builtin_clz(i);}
int field(int x){ x%=P; return x>=0?x:x+P;}
void multiply(int u[][Max],int v[][Max]){
    for(int i=0;i<n;i++)for(int j=0;j<n;j++){
        ll s=0; for(int k=0;k<n;k++)s+=ll(u[i][k])*v[k][j];
        work[i][j]=s%P;
    }
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)u[i][j]=work[i][j];
}
// Solve E(2) M = E(1/2)^t from bottom to top. With grade == nullptr
// this is the ordinary Serre matrix. Row and column labels start at zero.
void coxeter(ll *grade){
    for(int i=n-1;i>=0;i--){
        for(int j=0;j<n;j++){
            int v=i==j;
            if((downset[i]>>j)&1) v=grade?power(2, (P-1-grade[edge[j][i]]%(P-1))%(P-1)):1;
            a[i][j]=v;
        }
        for(int mask=upset[i];mask;mask&=mask-1){
            int y=low(mask);
            int u=grade?power(2,(grade[edge[i][y]]%(P-1)+P-1)%(P-1)):1;
            for(int j=0;j<n;j++)a[i][j]=field(a[i][j]-ll(a[y][j])*u%P);
        }
    }
}
// A necessary congruence. Passing is not evidence of periodicity.
bool finiteorder(ll *g){
    coxeter(g);
    int exp= n<=5?120:n<=7?2520:n<=9?5040:n<=11?55440:720720;
    for(int i=0;i<n;i++)for(int j=0;j<n;j++) b[i][j]=int(i==j);
    for(;exp; exp>>=1) { if(exp&1)multiply(b,a); if(exp>1)multiply(a,a); }
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(b[i][j]!=int(i==j))return false;
    return true;
}
inline int head(int x, int *p) { while(x!=p[x])x=p[x];return x; }
ll row[Bound+1][Bound+1], vec[Bound+1], sol[Bound+1];
bool active[Bound+1];
int orig[Max][Max],square[Max][Max];
// A root-of-unity trace bound for powers one through four.
inline bool plausible() {
    int tr=0;
    for(int i=n-1;i>=0;i--){
        for(int j=0;j<n;j++)orig[i][j]=i==j || ((downset[i]>>j)&1);
        for(int mask=upset[i];mask;mask&=mask-1) {
            int y=low(mask);
            for(int j=0;j<n;j++)orig[i][j]-=orig[y][j];
        }
        tr+=orig[i][i];
    }
    if(abs(tr)>n)return false;
    ll z=0;
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)z+=ll(orig[i][j])*orig[j][i];
    if(abs(z)>n)return false;
    for(int i=0;i<n;i++){
        fill_n(square[i],n,0);
        for(int j=0;j<n;j++)if(int x=orig[i][j])
            for(int k=0;k<n;k++)square[i][k]+=x*orig[j][k];
    }
    ll w=0,v=0;
    for(int i=0;i<n;i++)for(int j=0;j<n;j++){
        w+=ll(orig[i][j])*square[j][i];v+=ll(square[i][j])*square[j][i];
    }
    if(abs(w)>n||abs(v)>n)return false;
    return true;
}
// Build the comparability graph and choose a spanning forest.
// Tree edges use dummy coordinate zero. All other edges get their
// own coordinate. edge is only read on strict comparisons.
void examine() {
    int tree[Max];
    fill_n(upset,n,0);
    iota(tree,tree+n,0);
    int maxe=0;
    int components=n;
    for(int j=1;j<n;j++) {
        int h=j;
        for(int s=downset[j];s;s&=s-1){
            int i=low(s); upset[i]|=1<<j;
            int x=head(i,tree);
            if(x!=h){tree[x]=h; edge[i][j]=0; --components;}
            else edge[i][j]=++maxe;
        }
    }
    if(components>1) return;
    ++conn[n]; if(!maxe) return;
    int extrema=0;
    for(int i=0;i<n;i++)extrema+=(downset[i]==0)-(upset[i]==0);
    if(extrema>0 || !plausible()) return;
    // The triangle relations after killing the tree variables.
    // Integer row elimination, using the highest nonzero coordinate
    // as pivot. Entries above a pivot are never consulted again.
    fill_n(active,maxe+1,false);
    int d=maxe;
    for(int j=0;j<n;j++)for(int s=downset[j];s;s&=s-1){
        int i=low(s); for(int t=upset[i]&downset[j];t;t&=t-1) {
            int l=low(t);
            fill_n(vec,maxe+1,0);
            ++vec[edge[i][j]]; --vec[edge[i][l]]; --vec[edge[l][j]];
            for(int p=maxe;p>=1;p--)if(vec[p]){
                if(!active[p]){
                    active[p]=true;
                    copy(vec+1,vec+p+1,row[p]+1);
                    --d;
                    if(!d)return;
                    break;
                }
                ll x=vec[p],y=row[p][p],c=gcd(x,y); x/=c;y/=c;
                ll v=0;
                for(int z=1;z<p;z++){
                    vec[z]=y*vec[z]-x*row[p][z];
                    if(vec[z])v=gcd(v,vec[z]);
                }
                if(v>1) for(int z=1;z<p;z++) vec[z]/=v;
            }
        }
    }
    ++loops[n];
    if(!finiteorder(nullptr))return;
    ++passA[n];
    // Give one free coordinate value one and solve from left to right.
    // Clear denominators by rescaling the prefix at each pivot.
    if(doWeights)for(int h=1;h<=maxe;h++)if(!active[h]){
        fill_n(sol,maxe+1,0); sol[h]=1;
        for(int p=h+1;p<=maxe;p++)if(active[p]){
            ll v=0;
            for(int z=1;z<p;z++)v-=row[p][z]*sol[z];
            ll c=gcd(v,row[p][p]);
            for(int z=1;z<p;z++)sol[z]*=row[p][p]/c;
            sol[p]=v/c;
        }
        for(int j=0;j<n;j++)for(int s=downset[j];s;s&=s-1){
            int i=low(s);for(int t=upset[i]&downset[j];t;t&=t-1){
                int l=low(t);assert(sol[edge[i][j]]==sol[edge[i][l]]+sol[edge[l][j]]);
            }
        }
        if(!finiteorder(sol))return;
    }
    ++pass[n];
    if(true){
        cout<<n<<" "<<d;
        for(int v=0;v<n;v++) cout<<" "<<downset[v];
        cout<<'\n'; if(pass[n]%100==0)cout.flush();
    }
}
int limitn;
// Each prefix is a poset in a linear extension. ideals is the sorted
// list of ALL its lower ideals, independently of the pruning below.
void generate(int at, int *ideals, int size){
    n=at; ++countAll[n]; if(at==limitn){examine();if(countAll[at]%100000000==0)cerr<<"visited "<<countAll[at]<<" passed "<<pass[at]<<endl;}
    if(at==limitn)return;
    // Prefix twins are interchangeable by a transposition. Break a tie
    // by putting the smaller label into the first distinguishing row.
    int twin[Max]={};
    for(int z=0;z<at;z++)for(int y=z-1;y>=0&&downset[y]==downset[z];y--){
        bool same=true;
        for(int h=z+1;h<at;h++)
            if(((downset[h]>>z)^(downset[h]>>y))&1){ same=false;break; }
        if(same)twin[z]|=1<<y;
    }
    int next[1<<Max];
    copy_n(ideals,size,next);
    for(int j=0;j<size;j++){
        int x=ideals[j];
        if(at && x<downset[at-1])continue;
        bool smallest=true;
        for(int l=x;l;l&=l-1)if(twin[low(l)]&~x){smallest=false;break;}
        if(!smallest)continue;
        downset[at]=x;
        // The new ideals containing vertex at are the old ideals
        // containing its entire predecessor set, with bit at appended.
        int b=size;
        for(int p=j;p<size;p++)if((ideals[p]&x)==x)next[b++]=(1<<at)|ideals[p];
        generate(at+1,next,b);
    }
}
int main(int argc,char**argv){
    limitn=argc>1?atoi(argv[1]):8;assert(4<=limitn&&limitn<=Max); int t[]={0};
    doWeights=argc<3;
    generate(0,t,1);
    cerr<<"n ordered connected shortlisted ordinary periodic weighted periodic"<<endl;
    for(int i=4;i<=limitn;i++)
        cerr<<i<<" "<<countAll[i]<<" "<<conn[i]<<" "<<loops[i]<<" "<<passA[i]<<" "<<pass[i]<<endl;
}
