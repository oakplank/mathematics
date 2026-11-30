// Enumerate all families of unordered 4/4 partitions of an 8-set up to S8.
// For each family, prove the requested upper bound on compatible 3/5 pairs.
// C++14, GCC or Clang. No solver, floating-point arithmetic or data files.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using Word = std::uint64_t;
using Perm = std::array<int, 8>;
constexpr int universe = 255, edgeCount = 15, tripleCount = 20;
constexpr int graphCount = 1 << edgeCount, familyCount = 1 << tripleCount;
constexpr Word one = 1;
int size8(int s) { return __builtin_popcount(static_cast<unsigned>(s)); }
int size64(Word s) { return __builtin_popcountll(s); }
int first(Word s) { return __builtin_ctzll(s); }  // Called only for a nonzero word.
Word bit(int i) { return one << i; }
void require(bool b, const char* why) { if (!b) throw std::runtime_error(why); }

struct Geometry {
    std::vector<int> edges, triples6, triples8, parts;
    int partIndex[256]{};
    Geometry() {
        // Low 15 bits: partitions with 6 and 7 together. High 20: apart.
        for (int s = 0; s < 64; ++s) {
            if (size8(s) == 2) edges.push_back(s);
            if (size8(s) == 3) triples6.push_back(s);
        }
        for (int e : edges) parts.push_back(192 | e);
        for (int t : triples6) parts.push_back(128 | t);
        for (int i = 0; i < 35; ++i)
            partIndex[parts[i]] = partIndex[universe ^ parts[i]] = i;
        for (int s = 0; s < 256; ++s)
            if (size8(s) == 3) triples8.push_back(s);
    }
};
const Geometry geom;

int image(int s, const Perm& perm) {
    int out = 0;
    for (int i = 0; i < 8; ++i)
        if (s & (1 << i)) out |= 1 << perm[i];
    return out;
}

// Table of images of subsets, obtained by splitting off the lowest set bit.
template <class T, std::size_t N>
void fillImages(std::array<T, N>& table, const std::vector<int>& moves, int offset) {
    table[0] = 0;
    for (unsigned s = 1; s < N; ++s)
        table[s] = table[s & (s-1)] | static_cast<T>(bit(moves[offset+first(s)]));
}

struct AnchorMove {
    std::array<Word, graphCount> graph;
    std::array<Word, 1024> low, high;
    explicit AnchorMove(const Perm& p) {
        std::vector<int> moves;
        for (int side : geom.parts) moves.push_back(geom.partIndex[image(side, p)]);
        fillImages(graph, moves, 0);
        fillImages(low, moves, 15);
        fillImages(high, moves, 25);
    }
};

struct InternalMove {
    std::array<int, 15> edges;
    std::array<int, 1024> low, high;
    explicit InternalMove(const Perm& p) {
        for (int i = 0; i < 15; ++i)
            edges[i] = geom.partIndex[image(geom.parts[i], p)];
        std::vector<int> moves;
        for (int i = 15; i < 35; ++i)
            moves.push_back(geom.partIndex[image(geom.parts[i], p)] - 15);
        fillImages(low, moves, 0);
        fillImages(high, moves, 10);
    }
    int graphImage(int g) const {
        int result = 0;
        while (g) {
            result |= 1 << edges[first(g)];
            g &= g-1;
        }
        return result;
    }
    int triplesImage(int t) const { return low[t & 1023] | high[t >> 10]; }
};

struct Symmetry {
    std::vector<AnchorMove> anchors;
    std::vector<InternalMove> internal;
    std::vector<int> representatives;
    std::array<int, graphCount> graphRep, toGraphRep;
    Symmetry() {
        // For each pair (a,b), move it to (6,7) in a fixed order.
        anchors.reserve(28);
        for (int a=0; a<8; ++a) for (int b=a+1; b<8; ++b) {
            Perm p{};
            int next = 0;
            for (int i=0; i<8; ++i) if (i!=a && i!=b) p[i] = next++;
            p[a] = 6; p[b] = 7;
            anchors.emplace_back(p);
        }
        // All maps that preserve the unordered distinguished pair.
        internal.reserve(1440);
        Perm p = {0,1,2,3,4,5,6,7};
        do {
            internal.emplace_back(p);
            std::swap(p[6],p[7]);
            internal.emplace_back(p);
            std::swap(p[6],p[7]);
        } while (std::next_permutation(p.begin(), p.begin()+6));
        graphRep.fill(-1);
        for (int g=0; g<graphCount; ++g) {
            if (graphRep[g] >= 0) continue;
            representatives.push_back(g);
            for (const auto& move : internal) graphRep[move.graphImage(g)] = g;
        }
        for (int g=0; g<graphCount; ++g) {
            int i=0;
            while (i<1440 && internal[i].graphImage(g)!=graphRep[g]) i+=2;
            require(i<1440, "cannot canonicalise graph");
            toGraphRep[g]=i;
        }
        require(representatives.size()==156, "six-point graph orbit count");
    }
};

// A selected triple s is a feasible triple with feasible complement.
// An edge expresses both directions of augmentation and, for disjoint
// triples, the two balanced partitions forced by downward closure.
struct Compatibility {
    std::array<Word,56> neighbours{};
    std::array<int,56> extensions{};
    Word candidates = 0;
    explicit Compatibility(Word balanced) {
        for (int i=0; i<56; ++i) {
            int s = geom.triples8[i];
            for (int x=1; x<=128; x<<=1)
                if (!(s & x) && (balanced & bit(geom.partIndex[s|x])))
                    extensions[i] |= x;
            if (extensions[i]) candidates |= bit(i);
        }
        for (int i=0; i<56; ++i) for (int j=0; j<i; ++j) {
            int s=geom.triples8[i], t=geom.triples8[j];
            if (!(extensions[i] & ~t) || !(extensions[j] & ~s)) continue;
            int outside = universe ^ (s|t);
            if (!(s&t) && (outside & ~extensions[i])) continue;
            neighbours[i] |= bit(j);
            neighbours[j] |= bit(i);
        }
    }

    // Greedy proper coloring gives an upper bound on clique size. Branch
    // in reverse color order. All still-available earlier vertices have
    // color at most bound[j]. Each recursion either uses vertex v or drops it.
    bool clique(Word avail, int need, Word& answer) const {
        if (!need) { answer=0; return true; }
        if (size64(avail)<need) return false;
        int ordered[56], bound[56], used=0, color=0;
        Word uncolored=avail;
        while (uncolored) {
            ++color;
            Word free=uncolored;
            while (free) {
                int v=first(free);
                ordered[used]=v; bound[used++]=color;
                uncolored &= ~bit(v);
                free &= ~bit(v) & ~neighbours[v];
            }
        }
        for (int j=used-1; j>=0 && bound[j]>=need; --j) {
            int v=ordered[j];
            if (clique(avail & neighbours[v], need-1, answer)) {
                answer |= bit(v); return true;
            }
            avail &= ~bit(v);
        }
        return false;
    }
};

struct Counts {
    std::array<Word,36> orbits{}, labelled{}, unresolved{};
    void add(Word balanced, int stabilizer) {
        require(stabilizer>0 && 40320%stabilizer==0, "invalid stabilizer");
        int m=size64(balanced);
        ++orbits[m];
        labelled[m] += 40320/stabilizer;
        Compatibility graph(balanced);
        Word answer=0;
        if (graph.clique(graph.candidates, (8*m)/5+1, answer)) {
            if (unresolved[m]<5) {
                std::cout << "UNRESOLVED m=" << m << " sides";
                for (int p=0; p<35; ++p) if (balanced & bit(p)) std::cout << ' ' << geom.parts[p];
                std::cout << " triples";
                for (int i=0; i<56; ++i) if (answer & bit(i)) std::cout << ' ' << geom.triples8[i];
                std::cout << std::endl;
            }
            ++unresolved[m];
        }
    }
};

void slice(const Symmetry& sym, int g, Counts& counts) {
    std::vector<const InternalMove*> stabilizer;
    for (const auto& move : sym.internal)
        if (move.graphImage(g)==g) stabilizer.push_back(&move);
    std::vector<int> triplesRep(familyCount,-1);
    for (int t=0; t<familyCount; ++t) {
        if (triplesRep[t]>=0) continue;
        int fixed=0;
        for (const auto* move : stabilizer) {
            int out=move->triplesImage(t);
            triplesRep[out]=t;
            fixed += (out==t);
        }
        // Complete this table below before using it to compare anchors.
        require(fixed>0, "missing identity");
    }
    for (int t=0; t<familyCount; ++t) {
        if (triplesRep[t]!=t) continue;
        int ties=0;
        for (const auto& anchor : sym.anchors) {
            Word out=anchor.graph[g] | anchor.low[t&1023] | anchor.high[t>>10];
            int g2=static_cast<int>(out & (graphCount-1));
            if (sym.graphRep[g2]<g) { ties=0; break; }
            if (sym.graphRep[g2]>g) continue;
            int t2=sym.internal[sym.toGraphRep[g2]].triplesImage(static_cast<int>(out>>15));
            int canonical=triplesRep[t2];
            if (canonical<t) { ties=0; break; }
            if (canonical==t) ++ties;
        }
        if (!ties) continue;
        int fixed=0;
        for (const auto* move : stabilizer) fixed+=(move->triplesImage(t)==t);
        counts.add(g | (static_cast<Word>(t)<<15), ties*fixed);
    }
}

int main(int argc,char** argv) {
    if (argc!=1 && argc!=3) { std::cerr<<"usage: check_eight [first_slice end_slice]\n"; return 1; }
    int lo=argc==1?0:std::stoi(argv[1]), hi=argc==1?156:std::stoi(argv[2]);
    require(0<=lo && lo<hi && hi<=156,"invalid slice range");
    Symmetry sym;
    Counts counts;
    for (int i=lo; i<hi; ++i) {
        slice(sym,sym.representatives[i],counts);
        if ((i+1)%20==0) std::cerr << "completed slice " << i+1 << "/" << hi << "\n";
    }
    std::cout<<"m orbits labelled unresolved\n";
    Word binomial=1,total=0,orbits=0,unresolved=0;
    for (int m=0; m<=35; ++m) {
        std::cout<<m<<' '<<counts.orbits[m]<<' '<<counts.labelled[m]<<' '<<counts.unresolved[m]<<'\n';
        if (lo==0 && hi==156) require(counts.labelled[m]==binomial,"missing labelled families");
        binomial=binomial*(35-m)/(m+1);
        total+=counts.labelled[m]; orbits+=counts.orbits[m]; unresolved+=counts.unresolved[m];
    }
    std::cout << "slices " << lo << ' ' << hi << " total " << total << " orbits " << orbits
              << " unresolved " << unresolved << std::endl;
    return unresolved?2:0;
}
