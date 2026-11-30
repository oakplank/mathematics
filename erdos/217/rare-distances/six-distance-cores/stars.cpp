// Independent direct star extension. The input words use lexicographic edge order.
#define main previous_enumerator_main
#include "../five-distance-cores/patterns.cpp"
#undef main
#include <unordered_map>

int main(int argc, char **argv) {
    if (argc != 3 && argc != 4) throw runtime_error("stars six-table seven-output [--direct]");
    ifstream in(argv[1]);
    ofstream out(argv[2]);
    if (!in || !out) throw runtime_error("cannot open input or output");
    vector<Matrix> source;
    unordered_set<Key> allowed;
    string row;
    while (in >> row) {
        if (row.size() != 15) throw runtime_error("expected a six-point word");
        Matrix d{};
        int pos = 0;
        for (int i=0; i<6; ++i) for (int j=i+1; j<6; ++j)
            d[i][j]=d[j][i]=row[pos++]-'0';
        source.push_back(d);
        auto perm=vertices(6);
        do { allowed.insert(encode(d,perm)); } while (next_permutation(perm.begin(),perm.end()));
    }
    // First extend the initial five selected vertices. Index the final star edge
    // by the resulting six-point word, then check all other six-point deletions.
    unordered_map<Key,vector<Key>> by_five;
    for (Key w:allowed) by_five[w >> 15].push_back(w & 32767);
    set<Key> found;
    for (auto &d:source) {
        Key first=encode(d,vertices(6));
        auto normalized=decode(first,6);
        Key five=first >> 15;
        int used=0;
        for (int j=1;j<5;++j) for (int i=0;i<j;++i) used=max(used,normalized[i][j]);
        if (argc==4 && string(argv[3])=="--direct") {
            int used_six=used;
            for (int i=0;i<5;++i) used_six=max(used_six,normalized[i][5]);
            add_vertex(normalized,7,0,used_six,6,&allowed,found);
            continue;
        }
        for (Key star:by_five.at(five)) {
            int labels[5], largest=used;
            for (int i=4;i>=0;--i) {
                labels[i]=int(star & 7); star >>= 3; largest=max(largest,labels[i]);
            }
            // Inject the freshly introduced labels into unused names on the five.
            auto names=vertices(7);
            do {
                int max_seen=0;
                for (int i=0;i<5;++i) {
                    int c=names[labels[i]];
                    normalized[6][i]=normalized[i][6]=c;
                }
                for(int j=1;j<=6;++j) for(int i=0;i<j;++i)
                    if (i!=5 || j!=6) max_seen=max(max_seen,normalized[i][j]);
                for (int last=1;last<=min(6,max_seen+1);++last) {
                    normalized[5][6]=normalized[6][5]=last;
                    bool good=true;
                    for (int drop=0;drop<5 && good;++drop) {
                        auto order=vertices(7);
                        order.erase(order.begin()+drop);
                        good=allowed.count(encode(normalized,order));
                    }
                    if (good && local(normalized,7)) found.insert(canonical(normalized,7));
                }
                // Jump over permutations of unused names with the same injection.
                reverse(names.begin()+largest+1,names.end());
            } while (next_permutation(names.begin()+used+1,names.end()));
        }
    }
    size_t six=0;
    for (Key key:found) {
        auto d=decode(key,7);
        int largest=0;
        for (auto &r:d) largest=max(largest,*max_element(r.begin(),r.end()));
        if (largest==6) {out << key << '\n'; ++six;}
    }
    cout << "Six-point inputs " << source.size() << ", ordered words " << allowed.size()
         << ", locally admissible seven-point patterns with exactly six colors " << six << '\n';
    return 0;
}
