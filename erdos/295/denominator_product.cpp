// Exact unit-fraction search. Build with g++ -O3 -fopenmp and -lgmpxx -lgmp.
#include <gmpxx.h>
#include <omp.h>
#include <algorithm>
#include <array>
#include <atomic>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

using U64 = std::uint64_t;
using U128 = unsigned __int128;
constexpr U64 scale = U64(1) << 53;
constexpr int table_size = 16384, max_terms = 48;
constexpr int primes[] = {7,11,13,17,19,23,29,31,37,41,43,47,53};
constexpr unsigned masks = 1u << 13;
std::array<U64, masks> prime_product;
std::array<unsigned,table_size+1> divides;
std::array<U64,table_size+max_terms+1> floor_unit, cumulative;
std::array<std::array<U64,max_terms+1>,table_size+1> consecutive_product;
std::atomic<bool> solved{false};
int terms, split;

struct State {
    int used = 0, lower = 0;
    U64 high = scale;
    unsigned seen = 0, once = 0;
    std::array<unsigned,max_terms> path{};
};
struct Counts {
    U64 nodes = 0, exact = 0, wide = 0;
};
std::vector<State> frontier;

void prepare() {
    prime_product[0] = 1;
    for (unsigned m = 1; m < masks; ++m)
        prime_product[m] = prime_product[m & (m-1)] * primes[__builtin_ctz(m)];
    for (int d = 1; d < (int)floor_unit.size(); ++d) {
        floor_unit[d] = scale/d;
        cumulative[d] = cumulative[d-1] + floor_unit[d];
        if (d > table_size) continue;
        for (int i=0; i<13; ++i) if (d%primes[i]==0) divides[d] |= 1u << i;
        U64 p = 1;
        for (int i=0; i<=max_terms; ++i) {
            consecutive_product[d][i] = p;
            U128 next = U128(p)*(d+i);
            p = next > prime_product.back() ? prime_product.back() : U64(next);
        }
    }
}

// A selected prime dividing exactly one prefix denominator must divide the
// reduced residual denominator, hence the product of the remaining denominators.
bool insufficient(U64 low, int d, int left, U64 mandatory) {
    U64 head = cumulative[d+left-2] - cumulative[d-1] + left-1;
    if (low <= head) return false;
    U64 gap = low - head;
    if (gap > floor_unit[d+left-1]+1) return true;
    // For sorted tail denominators with product >= mandatory, move the first
    // left-1 down to d,...,d+left-2 and increase the largest to conserve product.
    // Each move increases the reciprocal sum, so the resulting maximum is safe.
    return U128(gap)*mandatory > U128(scale)*consecutive_product[d][left-1];
}

mpq_class residual(const State& s) {
    mpq_class r(1);
    for (int i=0; i<s.used; ++i) r -= mpq_class(1,s.path[i]);
    return r;
}

void witness(const State& s, const mpz_class& x, const mpz_class& y) {
    if (!solved.exchange(true)) {
        std::cout << "WITNESS";
        for (int i=0; i<s.used; ++i) std::cout << ' ' << s.path[i];
        std::cout << ' ' << x << ' ' << y << std::endl;
    }
}

#include "pair_divisors.hpp"

bool solve_pair(const mpq_class& r, const mpz_class& start, mpz_class& answer_x, mpz_class& answer_y) {
    if (r<=0) return false;
    mpz_class a=r.get_num(), b=r.get_den();
    mpz_class lo=b/a+1, hi=(2*b-1)/a;
    if (lo<start) lo=start;
    if (lo>hi) return false;
    // For a reduced a/b = 1/x+1/y, ax-b divides gcd(x,b)^2.
    // Thus ax-b <= x^2. When hi < a/2 this gives the smaller-root bound.
    if (2*hi < a) {
        mpz_class delta=a*a-4*b;
        if (delta>0) {
            mpz_class root;
            mpz_sqrt(root.get_mpz_t(),delta.get_mpz_t());
            mpz_class cut=(a-root)/2;
            if (hi>cut) hi=cut;
        }
    }
    auto result=pair_by_divisors(a,b,lo,hi,answer_x,answer_y);
    if (result!=PairDecision::skip) return result==PairDecision::present;
    for (mpz_class x=lo; x<=hi; ++x) {
        mpz_class den=a*x-b, num=b*x;
        if (mpz_divisible_p(num.get_mpz_t(),den.get_mpz_t())) {
            answer_x=x;
            answer_y=num/den;
            return true;
        }
    }
    return false;
}

// Rare path: continue with unbounded integers when an interior denominator
// crosses the precomputed table. The table changes speed only.
bool wide_search(mpq_class r, mpz_class lower, int left, std::vector<mpz_class>& path) {
    if (solved.load(std::memory_order_relaxed) || r<=0) return false;
    if (left==2) {
        mpz_class x,y;
        if (!solve_pair(r,lower,x,y)) return false;
        path.push_back(x);
        path.push_back(y);
        if (!solved.exchange(true)) {
            std::cout << "WITNESS";
            for (const auto& x:path) std::cout << ' ' << x;
            std::cout << std::endl;
        }
        return true;
    }
    mpz_class first=r.get_den()/r.get_num()+1;
    if (first<lower) first=lower;
    for (mpz_class x=first;; ++x) {
        mpq_class maximum(0);
        for (int j=0; j<left; ++j) maximum+=mpq_class(1,x+j);
        if (maximum<r) return false;
        path.push_back(x);
        if (wide_search(r-mpq_class(1,x),x+1,left-1,path)) return true;
        path.pop_back();
    }
}

void search(State& s, Counts& counts, bool splitting) {
    if (solved.load(std::memory_order_relaxed)) return;
    if (splitting && s.used==split) {
        frontier.push_back(s);
        return;
    }
    ++counts.nodes;
    int left=terms-s.used;
    U64 used=s.used;
    U64 low=s.high>used ? s.high-used : 0;
    U64 lower=std::max<U64>(s.lower, scale/s.high+1);
    U64 upper=low ? left*scale/low : std::numeric_limits<U64>::max();
    for (U64 x=lower; x<=upper; ++x) {
        if (x>table_size) {
            if (left==2) {
                ++counts.wide;
                mpz_class a,b;
                if (solve_pair(residual(s),table_size+1,a,b)) witness(s,a,b);
            }
            else {
                std::vector<mpz_class> path(s.path.begin(),s.path.begin()+s.used);
                wide_search(residual(s),table_size+1,left,path);
            }
            return;
        }
        if (insufficient(low,x,left,prime_product[s.once])) break;
        U64 next_high=s.high-floor_unit[x];
        if (!next_high) continue;
        U64 next_low=next_high>used+1 ? next_high-used-1 : 0;
        unsigned once=(s.once & ~divides[x]) | (divides[x] & ~s.seen);
        if (left==2) {
            // y must be a multiple of every prime that still occurs only once.
            U64 p=prime_product[once];
            U64 min_y=std::max<U64>(x+1,(scale+next_high-1)/next_high);
            if (next_low && (scale/next_low)/p < (min_y+p-1)/p) continue;
            ++counts.exact;
            mpq_class last=residual(s)-mpq_class(1,(unsigned long)x);
            if (last>0 && last.get_num()==1 && last.get_den()>x) {
                witness(s,mpz_class((unsigned long)x),last.get_den());
                return;
            }
        } else {
            unsigned previous_once=s.once, previous_seen=s.seen;
            int previous_lower=s.lower;
            U64 previous_high=s.high;
            s.path[s.used++]=x;
            s.lower=x+1; s.high=next_high; s.once=once; s.seen|=divides[x];
            search(s,counts,splitting);
            --s.used;
            s.lower=previous_lower; s.high=previous_high; s.once=previous_once; s.seen=previous_seen;
            if (solved.load(std::memory_order_relaxed)) return;
        }
    }
}

#include "threshold_partition.hpp"

int main(int argc, char** argv) {
    if (argc!=4 && argc!=6) return 2;
    State s;
    s.lower=std::stoi(argv[1]); terms=std::stoi(argv[2]); int threads=std::stoi(argv[3]);
    if (s.lower<2 || terms<2 || terms>max_terms || threads<1) return 2;
    split=std::min(20,terms-2);
    prepare();
    if (argc==6) return partition_search(s,threads,std::stoi(argv[4]),std::stoi(argv[5]));
    Counts initial;
    search(s,initial,true);
    U64 nodes=initial.nodes, exact=0, wide=0;
    #pragma omp parallel for num_threads(threads) schedule(dynamic) reduction(+:nodes,exact,wide)
    for (std::size_t i=0; i<frontier.size(); ++i) {
        Counts c;
        search(frontier[i],c,false);
        nodes+=c.nodes; exact+=c.exact; wide+=c.wide;
    }
    std::cout << "minimum=" << s.lower << " terms=" << terms << " found=" << solved
              << " prefixes=" << nodes << " single-term checks=" << exact
              << " wide two-term checks=" << wide << "\n";
    return solved ? 10 : 0;
}
