// A separate verifier of the finite lemma. Only six points are relabelled.
// It proves bounds on Boolean intervals and uses independent-set branching.
#include <array>
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using Mask = std::uint64_t;
Mask flag(int i) { return Mask(1)<<i; }
int weight(Mask x) { return __builtin_popcountll(x); }
int low(Mask x) { return __builtin_ctzll(x); }  // Only nonempty masks.
void check(bool ok, const char* why) { if (!ok) throw std::runtime_error(why); }
bool contained(int a, int b) { return (a&b)==a; }

struct Rules {
    int n, k;
    std::vector<int> sides, small;
    std::vector<std::vector<int>> incident;
    std::vector<std::vector<Mask>> blocked;

    explicit Rules(int points) : n(points), k(points/2) {
        const int full=(1<<n)-1;
        for (int s=0; s<=full; ++s) {
            if (weight(s)==k-1) small.push_back(s);
            if (weight(s)==k && (s & (1<<(n-1)))) sides.push_back(s);
        }
        for (int s : small) {
            std::vector<int> splits;
            Mask incidentMask=0;
            for (unsigned p=0; p<sides.size(); ++p)
                if (contained(s,sides[p]) || contained(s,full^sides[p])) {
                    splits.push_back(p);
                    incidentMask |= flag(p);
                }
            incident.push_back(splits);
            std::vector<Mask> row(1<<splits.size());
            for (int j=0; j<static_cast<int>(small.size()); ++j) {
                int t=small[j], bigS=full^s, bigT=full^t;
                Mask forced=0, options=0;
                for (unsigned p=0; p<sides.size(); ++p) {
                    int a=sides[p], b=full^a;
                    // These k-sets are subsets of a selected complementary (k+1)-set.
                    auto must = [&](int z) { return contained(z,bigS) || contained(z,bigT); };
                    if (must(a) && must(b)) forced |= flag(p);
                    // Augment s toward bigT. The other side lies in bigS.
                    auto extends = [&](int z) { return contained(s,z) && ((z^s)&bigT)!=0; };
                    if (extends(a) || extends(b)) options |= flag(p);
                }
                check(((forced|options) & ~incidentMask)==0, "incomplete local coordinates");
                for (unsigned u=0; u<row.size(); ++u) {
                    Mask available=0;
                    for (unsigned h=0; h<splits.size(); ++h)
                        if (u & (1<<h)) available |= flag(splits[h]);
                    if ((forced & ~available) || !(available & options)) row[u] |= flag(j);
                }
            }
            blocked.push_back(row);
        }
    }
};

struct Conflicts {
    std::array<Mask,56> incompatible{};
    Mask possible=0;
    Conflicts(const Rules& rules, Mask upper) {
        for (unsigned i=0; i<rules.small.size(); ++i) {
            unsigned u=0;
            for (unsigned j=0; j<rules.incident[i].size(); ++j)
                if (upper & flag(rules.incident[i][j])) u |= 1<<j;
            incompatible[i]=rules.blocked[i][u];
            if (!(incompatible[i] & flag(i))) possible |= flag(i);
        }
        // A pair is forbidden if either directed requirement fails.
        for (Mask left=possible; left; left &= left-1) {
            int i=low(left);
            for (Mask row=incompatible[i]&possible; row; row &= row-1)
                incompatible[low(row)] |= flag(i);
        }
    }

    bool upperBound(Mask vertices, int cap, bool exact) const {
        if (cap<0) return false;
        if (weight(vertices)<=cap) return true;
        // Partition the vertices into groups of mutually incompatible sets.
        // A feasible family contributes at most one member of each group.
        Mask remaining=vertices;
        for (int groups=0; groups<cap && remaining; ++groups) {
            Mask group=remaining;
            while (group) {
                int v=low(group);
                remaining &= ~flag(v);
                group = (group & ~flag(v)) & incompatible[v];
            }
        }
        if (!remaining) return true;
        if (!exact) return false;
        // Split on a maximum-degree vertex. In the second child it is selected.
        int degree=0, pivot=-1;
        for (Mask left=vertices; left; left &= left-1) {
            int v=low(left), d=weight(incompatible[v] & vertices);
            if (d>degree) { degree=d; pivot=v; }
        }
        if (!degree) return false;  // All remaining vertices are compatible.
        vertices &= ~flag(pivot);
        return upperBound(vertices & ~incompatible[pivot],cap-1,true)
            && upperBound(vertices,cap,true);
    }
};

Mask choose(int n,int k) {
    Mask c=1;
    for (int j=1; j<=k; ++j) c=c*(n-j+1)/j;
    return c;
}

struct IntervalProof {
    const Rules& rules;
    std::array<Mask,36> labelled{};
    Mask leaves=0, exactLeaves=0;
    explicit IntervalProof(const Rules& r) : rules(r) {}
    void visit(Mask lower, Mask optional, const Conflicts& top, unsigned multiplicity) {
        int m=weight(lower), d=weight(optional);
        int cap=2*rules.k*m/(rules.k+1);
        // The compatibility relation grows when partitions are added.
        // Use the entire upper graph with the cap for the lower endpoint.
        if (top.upperBound(top.possible,cap,false) || !optional) {
            if (!optional) {
                ++exactLeaves;
                check(top.upperBound(top.possible,cap,true),"oversized compatible family");
            }
            ++leaves;
            for (int j=0; j<=d; ++j) labelled[m+j] += multiplicity*choose(d,j);
            return;
        }
        Mask pick=optional & -optional;
        Mask rest=optional ^ pick;
        visit(lower|pick,rest,top,multiplicity);
        Conflicts without(rules,lower|rest);
        visit(lower,rest,without,multiplicity);
    }
    void verifyCoverage() const {
        int count=static_cast<int>(rules.sides.size());
        for (int m=0; m<=count; ++m)
            check(labelled[m]==choose(count,m),"an interval coverage count is wrong");
    }
};

// Hypergraphs of triples on six points. Traverse each orbit by the five
// adjacent swaps. The other 15 balanced partitions remain individually free.
struct Swap {
    std::array<unsigned,1024> a{}, b{};
    Swap(int i,const Rules& rules) {
        for (int j=0; j<20; ++j) {
            int old=rules.sides[j], updated=old;
            int mask=(1<<i)|(1<<(i+1));
            if ((old&mask)!=0 && (old&mask)!=mask) updated ^= mask;
            auto it=std::find(rules.sides.begin(),rules.sides.begin()+20,updated);
            check(it!=rules.sides.begin()+20,"swap leaves first 20 splits");
            unsigned index=static_cast<unsigned>(it-rules.sides.begin());
            if (j<10) a[1u<<j]=1u<<index;
            else b[1u<<(j-10)]=1u<<index;
        }
        for (int j=1; j<1024; ++j) {
            a[j] |= a[j&(j-1)] | a[j&-j];
            b[j] |= b[j&(j-1)] | b[j&-j];
        }
    }
    unsigned apply(unsigned h) const { return a[h&1023] | b[h>>10]; }
};

int main(int argc,char** argv) {
    // An optional argument bounds the number of six-point hypergraph orbits.
    if (argc>2) return 1;
    int limit=argc==2?std::stoi(argv[1]):(1<<20);
    check(limit>0,"limit must be positive");
    for (int n : {2,4,6}) {
        Rules rules(n);
        Mask all=flag(static_cast<int>(rules.sides.size()))-1;
        IntervalProof proof(rules);
        proof.visit(0,all,Conflicts(rules,all),1);
        proof.verifyCoverage();
        std::cout << "n="<<n<<" families="<<(all+1)<<" intervals="<<proof.leaves<<" PASS\n";
    }
    Rules rules(8);
    Mask all=flag(35)-1, optional=all^(flag(20)-1);
    Conflicts full(rules,all);
    check(!full.upperBound(full.possible,55,true), "strengthened inequality survived full family");
    std::vector<Swap> swaps;
    for (int i=0; i<5; ++i) swaps.emplace_back(i,rules);
    std::vector<bool> seen(1<<20,false);
    std::vector<unsigned> orbit;
    IntervalProof proof(rules);
    int classes=0;
    for (unsigned h=0; h<(1<<20) && classes<limit; ++h) {
        if (seen[h]) continue;
        orbit.clear(); orbit.push_back(h); seen[h]=true;
        for (unsigned j=0; j<orbit.size(); ++j) for (const auto& swap : swaps) {
            unsigned newH=swap.apply(orbit[j]);
            if (!seen[newH]) { seen[newH]=true; orbit.push_back(newH); }
        }
        proof.visit(h,optional,Conflicts(rules,h|optional),static_cast<unsigned>(orbit.size()));
        ++classes;
        if (classes%500==0) std::cerr<<"verified "<<classes<<" hypergraph orbits\n";
    }
    if (argc==1) proof.verifyCoverage();
    Mask total=0;
    for (Mask a : proof.labelled) total+=a;
    std::cout<<"n=8 hypergraph_orbits="<<classes<<" families="<<total
             <<" proof_intervals="<<proof.leaves<<" singleton_intervals="<<proof.exactLeaves
             <<(argc==1?" FULL PASS":" PARTIAL PASS")<<std::endl;
}
