// Test whether deleting three disjoint pairs on nine points can leave six distances.
// The previous star verifier supplies the public six-pattern table and its index.
#define main equal_length_star_main
#include "../matching-join/star.cpp"
#undef main
#include <bitset>

struct MarkedPairs {
    Solver table;
    Matrix d{};
    array<int,3> mate{};
    array<array<int,3>,5> partitions{{
        {{7,7,7}}, {{8,7,7}}, {{7,8,7}}, {{7,7,8}}, {{7,8,9}}
    }};
    array<array<long long,5>,10> passed{};
    set<string> answers[5];
    set<string> eight_answers;
    long long shared[10]{};
    bool capacities;
    int target_size;

    MarkedPairs(const string& path, bool use_caps,int target):
        table(path),capacities(use_caps),target_size(target) {
        if(target!=8 && target!=9) throw runtime_error("target must be eight or nine");
    }

    int length(int a, int b, const array<int,3>& special) const {
        int c=d[a][b];
        return c<=6 ? c : special[c-7];
    }

    bool subset(const Vertices& v, const array<int,3>& special) const {
        int names[10]{}, used=0;
        Key key=0;
        for(size_t j=1;j<v.size();++j) for(size_t i=0;i<j;++i) {
            int c=length(v[i],v[j],special);
            if(!names[c]) names[c]=++used;
            if(used>=7) return true;
            key=(key<<3)|names[c];
        }
        return v.size()==6 && table.allowed.count(key);
    }

    void inspect(int n, unsigned active) {
        ++shared[n];
        array<int,6> frequency{};
        for(int a=0;a<n;++a) {
            int degree[7]{};
            for(int b=0;b<n;++b) if(a!=b && d[a][b]<=6) {
                if(++degree[d[a][b]]>=4) return;
                if(a<b) ++frequency[d[a][b]-1];
            }
        }
        if(capacities) {
            sort(frequency.rbegin(), frequency.rend());
            for(int i=0;i<6;++i) if(frequency[i]>9-i) return;
        }
        unsigned next=0;
        for(int pattern=0;pattern<5;++pattern) if(active&(1u<<pattern)) {
            const auto& special=partitions[pattern];
            bool ok=true;
            for(const auto& seven:table.seven[n]) if(!subset(seven,special)) {ok=false;break;}
            if(ok) for(const auto& six:table.six[n]) if(!subset(six,special)) {ok=false;break;}
            if(!ok) continue;
            ++passed[n][pattern];
            next|=1u<<pattern;
            if(n==8 && target_size==8) {
                string word;
                for(int i=0;i<n;++i) for(int j=i+1;j<n;++j)
                    word+=char('0'+length(i,j,special));
                eight_answers.insert(word);
            }
            if(n==9) {
                string word;
                for(int i=0;i<n;++i) for(int j=i+1;j<n;++j)
                    word+=char('0'+length(i,j,special));
                answers[pattern].insert(word);
            }
        }
        if(next && n<target_size) add(n,next);
    }

    void fill_cross_edges(int vertex, int k, unsigned active) {
        if(k==vertex) {inspect(vertex+1,active); return;}
        for(int c=1;c<=6;++c) {
            d[vertex][k]=d[k][vertex]=c;
            fill_cross_edges(vertex,k+1,active);
        }
    }

    void add(int vertex, unsigned active) {
        const int peer=mate[vertex-6];
        Vertices common;
        for(int i=0;i<6;++i) if(i!=peer) common.push_back(i);
        const auto candidates=table.stars.find(encode(d,common));
        if(candidates==table.stars.end()) return;
        // Rename a six-pattern so its five old vertices agree with this face.
        array<int,7> labels{};
        bool seen[7]{};
        int fixed=0;
        for(int j=1;j<5;++j) for(int i=0;i<j;++i) {
            const int color=d[common[i]][common[j]];
            if(!seen[color]) {seen[color]=true;labels[++fixed]=color;}
        }
        int pos=fixed;
        for(int c=1;c<=6;++c) if(!seen[c]) labels[++pos]=c;
        d[vertex][peer]=d[peer][vertex]=7+vertex-6;
        do {
            for(Key tail:candidates->second) {
                for(int i=4;i>=0;--i) {
                    d[vertex][common[i]]=d[common[i]][vertex]=labels[tail&7];
                    tail>>=3;
                }
                fill_cross_edges(vertex,6,active);
            }
        } while(next_permutation(labels.begin()+fixed+1,labels.end()));
    }

    void run(int limit) {
        for(int s=0;s<min(limit,int(table.input.size()));++s) {
            d=table.input[s];
            for(int a=0;a<6;++a) for(int b=a+1;b<6;++b) {
                if(target_size==8) {
                    mate={{a,b,0}};
                    add(6,31u);
                } else for(int c=b+1;c<6;++c) {
                    mate={{a,b,c}};
                    add(6,31u);
                }
            }
        }
        cout<<"Common candidates at sizes 7, 8, 9: "<<shared[7]<<' '<<shared[8]<<' '<<shared[9]<<'\n';
        for(const auto& word:eight_answers) cout<<"EIGHT "<<word<<'\n';
        for(int i=0;i<5;++i) {
            for(int c:partitions[i]) cout<<c;
            cout<<" passed sizes 7, 8, 9: "<<passed[7][i]<<' '<<passed[8][i]<<' '<<passed[9][i]
                <<", distinct labeled 9-patterns "<<answers[i].size()<<'\n';
            for(const auto& word:answers[i]) cout<<"WORD "<<i<<' '<<word<<'\n';
        }
    }
};

int main(int argc,char**argv) {
    if(argc!=4 && argc!=5) throw runtime_error("Usage: marked residual-six-table maximum-inputs apply-capacities [8|9]");
    MarkedPairs test(argv[1],stoi(argv[3])!=0,argc==5?stoi(argv[4]):9);
    test.run(stoi(argv[2]));
}
