// Enumerate distance equality patterns. Every rejection holds in general position.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <set>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <vector>
using namespace std;

using Key = uint64_t;
using Matrix = array<array<int,7>,7>;

// Three bits per edge in increasing order of its larger endpoint.
Key encode(const Matrix &d, const vector<int> &order) {
    int rename[8]={}, used=0;
    Key key=0;
    for (int j=1; j<(int)order.size(); ++j)
        for (int i=0; i<j; ++i) {
            int c=d[order[i]][order[j]];
            if (!rename[c]) rename[c]=++used;
            key=(key<<3)|rename[c];
        }
    return key;
}

Matrix decode(Key key,int n) {
    Matrix d{};
    for (int j=n-1;j>0;--j)
        for (int i=j-1;i>=0;--i) {
            d[i][j]=d[j][i]=int(key&7);
            key>>=3;
        }
    return d;
}

vector<int> vertices(int n) {
    vector<int> v;
    for (int i=0;i<n;++i) v.push_back(i);
    return v;
}

Key canonical(const Matrix &d,int n) {
    array<int,8> sizes{};
    for (int j=1;j<n;++j) for (int i=0;i<j;++i) ++sizes[d[i][j]];
    array<array<int,7>,7> sig{};
    for (int i=0;i<n;++i) {
        for (int k=1;k<=7;++k) sig[i][k-1]=8*sizes[k];
        for (int j=0;j<n;++j) if (i!=j) ++sig[i][d[i][j]-1];
        sort(sig[i].begin(),sig[i].end());
    }
    auto order=vertices(n);
    sort(order.begin(),order.end(),[&](int a,int b) {
        return sig[a]<sig[b] || (sig[a]==sig[b] && a<b);
    });
    vector<pair<int,int>> blocks;
    for (int i=0,end;i<n;i=end) {
        end=i+1;
        while (end<n && sig[order[i]]==sig[order[end]]) ++end;
        if (end-i>1) blocks.emplace_back(i,end);
    }
    Key best=encode(d,order);
    while (true) {
        size_t i=0;
        for (;i<blocks.size();++i)
            if (next_permutation(order.begin()+blocks[i].first,order.begin()+blocks[i].second)) break;
        if (i==blocks.size()) return best;
        best=min(best,encode(d,order));
    }
}

bool local(const Matrix &d,int n) {
    for (int i=0;i<n;++i) {
        int deg[8]={};
        for (int j=0;j<n;++j) if (i!=j && ++deg[d[i][j]]>=4) return false;
    }
    for (int a=0;a<n;++a) for (int b=0;b<a;++b) {
        int bisector=0, types[8][8]={};
        for (int j=0;j<n;++j) if (j!=a && j!=b) {
            if (d[a][j]==d[b][j] && ++bisector>=3) return false;
            if (++types[d[a][j]][d[b][j]]>=3) return false;
        }
    }
    for (int a=0;a<n;++a) for (int b=0;b<a;++b)
        for (int c=0;c<b;++c) for (int e=0;e<c;++e)
            if (d[a][b]==d[c][e] && d[a][c]==d[b][e] && d[a][e]==d[b][c]) return false;
    return true;
}

using Triple=array<int,3>;
struct Term { int sign; Triple pos; };
using Minor=vector<Term>;
struct Geometry {
    int n,k,m,index[8][8][8]{};
    vector<Minor> minors;
    vector<Triple> monomials;
    // Expand the Gram determinants once using independent edge labels.
    Geometry(int size,int labels):n(size),k(labels) {
        for (int a=1;a<=k;++a) for (int b=a;b<=k;++b) for (int c=b;c<=k;++c) {
            Triple p={a,b,c};
            do { index[p[0]][p[1]][p[2]]=int(monomials.size()); }
            while (next_permutation(p.begin(),p.end()));
            monomials.push_back({a,b,c});
        }
        m=int(monomials.size());
        vector<Triple> triples;
        for (int a=1;a<n;++a) for (int b=a+1;b<n;++b) for (int c=b+1;c<n;++c)
            triples.push_back({a,b,c});
        for (size_t i=0;i<triples.size();++i) for (size_t j=i;j<triples.size();++j) {
            int terms[22][22][22]={};
            auto &rows=triples[i];
            Triple cols=triples[j];
            do {
                int inversions=(cols[0]>cols[1])+(cols[0]>cols[2])+(cols[1]>cols[2]);
                int edge[3][3];
                for (int s=0;s<3;++s) {
                    int a=rows[s], b=cols[s];
                    edge[s][0]=edge_id(0,a); edge[s][1]=edge_id(0,b);
                    edge[s][2]=(a==b)?0:-edge_id(a,b);
                }
                for (int a:edge[0]) for (int b:edge[1]) for (int c:edge[2]) if(a&&b&&c) {
                    Triple t={abs(a),abs(b),abs(c)};
                    sort(t.begin(),t.end());
                    terms[t[0]][t[1]][t[2]]+=((inversions+(a<0)+(b<0)+(c<0))%2)?-1:1;
                }
            } while(next_permutation(cols.begin(),cols.end()));
            Minor minor;
            for(int a=1;a<=21;++a) for(int b=a;b<=21;++b) for(int c=b;c<=21;++c)
                if (terms[a][b][c]) minor.push_back({terms[a][b][c],{a,b,c}});
            minors.push_back(minor);
        }
    }
    static int edge_id(int a,int b) {
        if(a>b) swap(a,b);
        return 1+b*(b-1)/2+a;
    }
    vector<vector<int>> equations(const Matrix &d) const {
        int color[22]={};
        for(int j=1;j<n;++j) for(int i=0;i<j;++i) color[edge_id(i,j)]=d[i][j];
        vector<vector<int>> rows;
        for (auto &minor:minors) {
            vector<int> row(m);
            for(auto &t:minor)
                row[index[color[t.pos[0]]][color[t.pos[1]]][color[t.pos[2]]]]+=t.sign;
            rows.push_back(move(row));
        }
        // Two pairs of matching opposite edges force a parallelogram.
        // Three equal sides and three equal radii force its triangle's centroid.
        set<vector<int>> linear;
        for(int a=0;a<n;++a) for(int b=a+1;b<n;++b) for(int c=0;c<n;++c) if(c!=a&&c!=b)
        for(int e=c+1;e<n;++e) if(e!=a&&e!=b) {
            array<int,7> coef{};
            if (d[a][c]==d[b][e] && d[a][e]==d[b][c]) {
                coef[a]=coef[b]=1;coef[c]=coef[e]=-1;
                add_affine(d,coef,linear);
            }
        }
        for(int a=0;a<n;++a) for(int b=a+1;b<n;++b) for(int c=b+1;c<n;++c)
        if(d[a][b]==d[a][c] && d[a][b]==d[b][c]) for(int e=0;e<n;++e)
        if(e!=a&&e!=b&&e!=c && d[a][e]==d[b][e] && d[a][e]==d[c][e]) {
            array<int,7> coef{};coef[a]=coef[b]=coef[c]=1;coef[e]=-3;
            add_affine(d,coef,linear);
        }
        for(auto &h:linear) for(int a=1;a<=k;++a) for(int b=a;b<=k;++b) {
            vector<int> row(m);
            for(int c=1;c<=k;++c) row[index[a][b][c]]+=h[c];
            rows.push_back(move(row));
        }
        return rows;
    }
    void add_affine(const Matrix &d,const array<int,7> &coef,set<vector<int>> &linear) const {
        for(int j=1;j<n;++j) {
            vector<int> row(k+1);
            for(int i=0;i<n;++i) {
                if(i!=j) row[d[i][j]]+=coef[i];
                if(i!=0) row[d[i][0]]-=coef[i];
            }
            auto v=find_if(row.begin(),row.end(),[](int x){return x!=0;});
            if (v==row.end()) continue;
            if (*v<0) for(int &x:row) x=-x;
            linear.insert(move(row));
        }
    }
};

// A full rank modulo 101 proves full rank over the rationals.
bool full_rank(vector<vector<int>> &rows,int m) {
    static array<int,101> inverse=[] {
        array<int,101> x{};
        for(int i=1;i<101;++i) for(int j=1;j<101;++j) if(i*j%101==1) x[i]=j;
        return x;
    }();
    vector<vector<int>> basis(m);
    int rank=0;
    for(auto &row:rows) {
        for(int &x:row) x=(x%101+101)%101;
        for(int j=0;j<m;++j) if(row[j]) {
            if(basis[j].empty()) {
                int scale=inverse[row[j]];
                for(int l=j;l<m;++l) row[l]=row[l]*scale%101;
                basis[j]=move(row);
                if(++rank==m) return true;
                break;
            }
            int scale=101-row[j];
            for(int l=j;l<m;++l) row[l]=(row[l]+scale*basis[j][l])%101;
        }
    }
    return false;
}

void add_vertex(Matrix &d,int n,int pos,int used,int limit,const unordered_set<Key> *shadows,
                set<Key> &out) {
    if(pos<n-1) {
        for(int c=1;c<=min(limit,used+1);++c) {
            d[pos][n-1]=d[n-1][pos]=c;
            add_vertex(d,n,pos+1,max(c,used),limit,shadows,out);
        }
        return;
    }
    if(shadows) for(int omit=0;omit<n-1;++omit) {
        auto order=vertices(n);
        order.erase(order.begin()+omit);
        if(!shadows->count(encode(d,order))) return;
    }
    if(local(d,n)) out.insert(canonical(d,n));
}

int main(int argc,char **argv) {
    if(argc<4) { cerr<<"patterns labels vertices output [allowed_previous_file | --compare public_local_file]\n";return 2; }
    int limit=stoi(argv[1]),stop=stoi(argv[2]);
    if(limit<2||limit>5||stop<3||stop>7) throw runtime_error("unsupported dimensions");
    int start=3;
    set<Key> keys={1};
    unordered_set<Key> shadows;
    if(argc==5) {
        keys.clear();
        ifstream file(argv[4]);
        if(!file) throw runtime_error("missing shadow file");
        Key key;
        while(file>>key) {
            keys.insert(key);
            Matrix d=decode(key,stop-1);
            auto v=vertices(stop-1);
            do{ shadows.insert(encode(d,v)); }while(next_permutation(v.begin(),v.end()));
        }
        start=stop;
    }
    for(int n=start;n<=stop;++n) {
        set<Key> next;
        for(Key k:keys) {
            Matrix d=decode(k,n-1);
            int used=0;
            for(auto &row:d) used=max(used,*max_element(row.begin(),row.end()));
            add_vertex(d,n,0,used,limit,argc==5?&shadows:nullptr,next);
        }
        keys=move(next);
        cout<<n<<" vertices, "<<keys.size()<<" local classes\n"<<flush;
    }
    if(argc==6 && string(argv[4])=="--compare") {
        ifstream table(argv[5]);
        if(!table) throw runtime_error("missing public local table");
        set<Key> reference;
        string word;
        while(table>>word) {
            if(int(word.size())!=stop*(stop-1)/2) throw runtime_error("bad reference word");
            if(*max_element(word.begin(),word.end())>'0'+limit) continue;
            Matrix d{};
            size_t t=0;
            for(int i=0;i<stop;++i) for(int j=i+1;j<stop;++j)
                d[i][j]=d[j][i]=word[t++]-'0';
            reference.insert(canonical(d,stop));
        }
        if(reference!=keys) throw runtime_error("public local table disagrees");
        cout<<"Exact set equality with published local patterns: "<<reference.size()<<"\n";
    }
    ofstream out(argv[3]);
    if(!out) throw runtime_error("cannot write output");
    vector<Geometry> geometries;
    for(int k=1;k<=limit;++k) geometries.emplace_back(stop,k);
    int count=0;
    for(Key key:keys) {
        auto d=decode(key,stop);
        int k=0;
        for(auto &row:d) k=max(k,*max_element(row.begin(),row.end()));
        auto &g=geometries[k-1];
        auto rows=g.equations(d);
        if(!full_rank(rows,g.m)) {out<<key<<"\n";++count;}
    }
    cout<<count<<" classes after the cubic rank test\n";
}
