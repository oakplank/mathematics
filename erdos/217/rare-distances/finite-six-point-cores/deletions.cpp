// Add all stars to each residual six-point word. Keep overlapping residual deletions.
#define main previous_patterns_main
#include "../five-distance-cores/patterns.cpp"
#undef main

struct Overlap {
    unordered_set<Key> residual;
    vector<vector<int>> deletions;
    set<Key> by_low[8];

    Overlap() {
        for (int i=0;i<6;++i) {
            auto order=vertices(7);
            order.erase(order.begin()+i);
            deletions.push_back(order);
        }
    }

    void stars(Matrix &d,int pos,int used) {
        if (pos<6) {
            for (int c=1;c<=min(7,used+1);++c) {
                d[pos][6]=d[6][pos]=c;
                stars(d,pos+1,max(c,used));
            }
            return;
        }
        if (used!=7) return;
        int low=1;
        for (auto &order:deletions) {
            unsigned mask=0;
            for (int j=1;j<6;++j) for (int i=0;i<j;++i)
                mask |= 1u << d[order[i]][order[j]];
            if (mask==254) continue;
            if (!residual.count(encode(d,order))) return;
            ++low;
        }
        if (low>=2 && local(d,7)) by_low[low].insert(canonical(d,7));
    }
};

int main(int argc,char **argv) {
    if (argc!=3) throw runtime_error("deletions residual-input output");
    ifstream in(argv[1]);
    ofstream out(argv[2]);
    if (!in || !out) throw runtime_error("file open failed");
    vector<Matrix> source;
    Overlap scan;
    string word;
    while (in>>word) {
        if(word.size()!=15) throw runtime_error("bad six-point word");
        Matrix d{};
        int k=0;
        for(int i=0;i<6;++i) for(int j=i+1;j<6;++j)
            d[i][j]=d[j][i]=word[k++]-'0';
        auto perm=vertices(6);
        do {scan.residual.insert(encode(d,perm));} while(next_permutation(perm.begin(),perm.end()));
        source.push_back(decode(encode(d,vertices(6)),6));
    }
    for(auto &d:source) {
        int used=0;
        for(auto &r:d) used=max(used,*max_element(r.begin(),r.end()));
        scan.stars(d,0,used);
    }
    for(int low=2;low<=7;++low) {
        cout<<"Residual deletions "<<low<<" seven-point words "<<scan.by_low[low].size()<<'\n';
        for(Key key:scan.by_low[low]) out<<low<<' '<<key<<'\n';
    }
}
