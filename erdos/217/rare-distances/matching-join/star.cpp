// Extend a six-point word on nine vertices. The three matching edges use
// label 7. The six other labels have capacities 4 through 9 in the full ten.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>
using namespace std;

using Key = uint64_t;
using Vertices = vector<int>;
using Matrix = array<array<int,9>,9>;
using Table = unordered_set<Key>;

Key encode(const Matrix& d, const Vertices& v) {
    int labels[8]{}, next=1;
    Key word=0;
    for(size_t j=1;j<v.size();++j) for(size_t i=0;i<j;++i) {
        int c=d[v[i]][v[j]];
        if(!c) throw runtime_error("unassigned edge");
        if(!labels[c]) labels[c]=next++;
        word=(word<<3) | labels[c];
    }
    return word;
}

struct Subset {
    Vertices v;
    explicit Subset(int mask) {
        for(int i=0;i<9;++i) if(mask&(1<<i)) v.push_back(i);
    }
};

struct Solver {
    vector<Matrix> input;
    Table allowed;
    unordered_map<Key,vector<Key>> stars;
    vector<Vertices> six[10], seven[10];
    long long visited[10]{}, valid[10]{};
    set<string> outputs;
    Matrix d{};
    int mates[3]{};

    explicit Solver(const string& path) {
        ifstream in(path);
        string w;
        while(in>>w) {
            if(w.size()!=15) throw runtime_error("bad six-point word");
            Matrix s{}; int pos=0;
            for(int i=0;i<6;++i) for(int j=i+1;j<6;++j)
                s[i][j]=s[j][i]=w[pos++]-'0';
            input.push_back(s);
            Vertices perm{0,1,2,3,4,5};
            do { allowed.insert(encode(s,perm)); }
            while(next_permutation(perm.begin(),perm.end()));
        }
        if(input.size()!=187) throw runtime_error("expected 187 residual six-point words");
        for(Key word:allowed) stars[word>>15].push_back(word&32767);
        for(int n=7;n<=9;++n) for(int mask=1<<(n-1);mask<(1<<n);++mask) {
            auto v=Subset(mask).v;
            if(v.size()==6) six[n].push_back(v);
            if(v.size()==7) seven[n].push_back(v);
        }
    }

    int colors(const Vertices& v) const {
        int mask=0;
        for(size_t i=0;i<v.size();++i) for(size_t j=0;j<i;++j)
            mask |= 1<<d[v[i]][v[j]];
        return mask;
    }

    bool admissible(int n) const {
        // Test every newly formed subset. Previous subsets passed earlier.
        for(const auto& v:seven[n]) if(colors(v)!=254) return false;
        for(const auto& v:six[n]) if(colors(v)!=254 && !allowed.count(encode(d,v))) return false;
        array<int,6> hist{};
        for(int i=0;i<n;++i) {
            int degree[8]{};
            for(int j=0;j<n;++j) if(i!=j) {
                int color=d[i][j];
                if(++degree[color]>=4) return false;
                if(i<j && color!=7) ++hist[color-1];
            }
        }
        sort(hist.rbegin(),hist.rend());
        for(int i=0;i<6;++i) if(hist[i]>9-i) return false;
        return true;
    }

    string word(int n) const {
        string w;
        for(int i=0;i<n;++i) for(int j=i+1;j<n;++j) w+=char('0'+d[i][j]);
        return w;
    }

    void finish_star(int n,int other) {
        if(other<n) {
            for(int c=1;c<=6;++c) {
                d[n][other]=d[other][n]=c;
                finish_star(n,other+1);
            }
            return;
        }
        ++visited[n+1];
        if(!admissible(n+1)) return;
        ++valid[n+1];
        if(n+1==9) {outputs.insert(word(9)); return;}
        grow(n+1);
    }

    void grow(int n) {
        int mate=mates[n-6];
        Vertices five;
        for(int i=0;i<6;++i) if(i!=mate) five.push_back(i);
        int map_to[7]{}, seen[7]{}, k=0;
        for(int j=1;j<5;++j) for(int i=0;i<j;++i) {
            int c=d[five[i]][five[j]];
            if(!seen[c]) {map_to[++k]=c; seen[c]=1;}
        }
        int j=k;
        for(int c=1;c<=6;++c) if(!seen[c]) map_to[++j]=c;
        const auto pos=stars.find(encode(d,five));
        if(pos==stars.end()) return;
        d[n][mate]=d[mate][n]=7;
        do {
            for(auto star:pos->second) {
                auto w=star;
                for(int i=4;i>=0;--i) {
                    d[n][five[i]]=d[five[i]][n]=map_to[w&7];
                    w>>=3;
                }
                finish_star(n,6);
            }
        } while(next_permutation(map_to+k+1,map_to+7));
    }

    void run(int limit) {
        for(int s=0;s<(int)input.size() && s<limit;++s) {
            d=input[s];
            for(int a=0;a<6;++a) for(int b=a+1;b<6;++b) for(int c=b+1;c<6;++c) {
                mates[0]=a; mates[1]=b; mates[2]=c;
                grow(6);
            }
        }
    }
};

int main(int argc,char** argv) {
    if(argc!=4) throw runtime_error("star six-table pattern-output max-inputs");
    Solver solver(argv[1]);
    solver.run(stoi(argv[3]));
    ofstream out(argv[2]);
    if(!out) throw runtime_error("cannot write nine-point words");
    for(const auto& w:solver.outputs) out<<w<<'\n';
    cout<<"Residual six-point inputs "<<solver.input.size()<<", ordered words "<<solver.allowed.size()<<'\n';
    for(int i=7;i<=9;++i) cout<<i<<"-point candidates "<<solver.visited[i]<<", passed "<<solver.valid[i]<<'\n';
    cout<<"Distinct nine-point words before isomorphisms "<<solver.outputs.size()<<'\n';
}
