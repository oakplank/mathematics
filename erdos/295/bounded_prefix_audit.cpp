// Bounded-prefix verifier with a prime-cover upper bound.
// g++ -O3 -fopenmp bounded_prefix_audit.cpp -lgmpxx -lgmp -o audit
// ./audit MINIMUM TERMS WORKERS [--split-dense]
// Each of the first TERMS-2 denominators is bounded by an exact gap.
// The final two are solved as a rational equation, without an arbitrary cap.
#include <gmpxx.h>
#include <algorithm>
#include <array>
#include <cstdint>
#include <functional>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

using Word = std::uint64_t;
constexpr Word unit=1000000000000000ULL;
constexpr int base_primes[]={11,13,17,19,23,29,31,37,41,43,47,53};
constexpr int masks=1<<12;
int cut, length, last_small, fourth_bound, checkpoint;
bool split_dense=false;
std::vector<Word> weight, cumulative;
std::vector<int> drop;
std::array<std::array<Word,49>,masks> max_final_weight;
constexpr int table_end=160;
std::array<Word,masks> required_product;
std::vector<Word> harmonic_upper;
Word& cell(int d,int terms,int bits) {
    return harmonic_upper[(static_cast<std::size_t>(d)*(length+1)+terms)*masks+bits];
}
// cell(d,t,m) bounds unit times the sum of t increasing reciprocals with
// denominators >= d. Each prime in m must divide some denominator.
// For t=1 their product divides that denominator. For t>1 at the outer
// boundary, the first t-1 terms are at most the consecutive harmonic sum,
// and the last denominator is at least the t-th root of the product.
// For d <= table_end a tail omits d or takes d and discharges the primes
// dividing d. Taking the maximum bounds both cases. Rounding is upward.
void make_table() {
    harmonic_upper.resize(static_cast<std::size_t>(table_end+2)*(length+1)*masks);
    for (int d=table_end+1;d>=cut;--d) {
        for(int m=0;m<masks;++m) {
            Word p=required_product[m];
            // The product of all 12 primes fits in Word; first <= p+d-1.
            Word first=(Word(d-1)/p+1)*p;
            cell(d,1,m)=unit/first+1;
        }
        for(int t=2;t<=length;++t) {
            if(d==table_end+1) {
                Word first=0;
                for (int j=0;j<t-1;++j) first+=unit/(d+j)+1;
                for(int m=0;m<masks;++m)
                    cell(d,t,m)=first+std::min(unit/(d+t-1)+1,max_final_weight[m][t]);
            } else {
                Word v=unit/d+1;
                for(int m=0;m<masks;++m)
                    cell(d,t,m)=std::max(cell(d+1,t,m),v+cell(d+1,t-1,m & ~drop[d]));
            }
        }
    }
}
using Prefix=std::vector<int>;
std::vector<Prefix> starts;
struct Counts { Word prefixes=0, exact_pairs=0, hits=0; };

mpq_class remainder(const Prefix& prefix) {
    mpq_class residual(1);
    for (int d:prefix) residual-=mpq_class(1,d);
    return residual;
}

// For very wide intervals, group possible x by g = gcd(x,b). Write x = gz
// and b = gh. Since gcd(h,z) = gcd(a,b) = 1, az-h is coprime to hz.
// The last denominator is ghz/(az-h), so 1 <= az-h <= g is necessary.
// This bounds z in each group even when the full interval for x is enormous.
bool wide_pair_by_gcd(const mpz_class& a, const mpz_class& b, const mpz_class& lo,
                      const mpz_class& hi, unsigned max_prefix) {
    std::vector<std::pair<unsigned,unsigned>> factors;
    mpz_class unfactored=b;
    for (unsigned p=2; p<=max_prefix && mpz_class(p)*p<=unfactored; p+=(p==2?1:2)) {
        unsigned power=0;
        while (mpz_divisible_ui_p(unfactored.get_mpz_t(),p)) {
            mpz_divexact_ui(unfactored.get_mpz_t(),unfactored.get_mpz_t(),p);
            ++power;
        }
        if (power) factors.emplace_back(p,power);
    }
    if (unfactored>1) {
        // The reduced b divides the least common multiple of the prefix.
        if (unfactored>max_prefix) throw std::logic_error("incomplete prefix factorization");
        factors.emplace_back(unfactored.get_ui(),1);
    }
    std::function<bool(std::size_t,const mpz_class&)> visit_divisors =
        [&](std::size_t i,const mpz_class& g) {
            if (i<factors.size()) {
                auto [p,e]=factors[i];
                mpz_class value=g;
                for (unsigned j=0; j<=e && value<=hi; ++j,value*=p)
                    if (visit_divisors(i+1,value)) return true;
                return false;
            }
            mpz_class h=b/g;
            mpz_class first=(lo+g-1)/g, last=hi/g, bound=(h+g)/a;
            if (last>bound) last=bound;
            for (mpz_class z=first; z<=last; ++z) {
                mpz_class divisor=a*z-h, numerator=b*z;
                if (mpz_divisible_p(numerator.get_mpz_t(),divisor.get_mpz_t())) return true;
            }
            return false;
        };
    return visit_divisors(0,1);
}

bool exact_pair(const Prefix& prefix, Word first, Word last) {
    mpq_class r=remainder(prefix);
    if (r<=0) return false;
    mpz_class a=r.get_num(), b=r.get_den(), lo=b/a+1, hi=(2*b-1)/a;
    if (lo<first) lo=first;
    if (last!=UINT64_MAX && hi>last) hi=last;
    if (lo>hi) return false;
    // b divides x*y. Since x<=hi, this gives 1/y<=hi/b.
    // Hence a/b <= 1/x+hi/b, or x <= b/(a-hi) when a>hi.
    if (a>hi) {
        mpz_class limit=b/(a-hi);
        if (hi>limit) hi=limit;
    }
    if (hi-lo>500000)
        return wide_pair_by_gcd(a,b,lo,hi,prefix.back());
    for (mpz_class x=lo; x<=hi; ++x) {
        mpz_class numerator=b*x, denominator=a*x-b;
        if (mpz_divisible_p(numerator.get_mpz_t(),denominator.get_mpz_t()))
            return true;
    }
    return false;
}

void visit(Prefix& prefix, Word total, int mask, int seen, Counts& counts, bool partition) {
    int used=prefix.size(), left=length-used;
    if (partition && used>=checkpoint) {
        // A nearly consecutive prefix leaves a small residual and can keep
        // one worker busy after the rest finish. Subdivide those jobs.
        int holes=prefix.back()-cut+1-used;
        if (!split_dense || holes>=3 || used>=length-2 || (used>=length-4 && holes>=1)) {
            starts.push_back(prefix);
            return;
        }
    }
    ++counts.prefixes;
    // M*r lies between M-total-used and M-total. All small input weights
    // are rounded down. Bounds get wider as more terms are used.
    if (total>=unit) return;
    Word high=unit-total, low=high>Word(used)?high-used:0;
    Word begin=prefix.empty()?cut:prefix.back()+1;
    begin=std::max(begin,unit/high+1);
    if (begin<=table_end && cell(begin,left,mask)<low) return;
    if (left==2) {
        // The largest denominator must reach the precomputed integer root.
        // Independent bound on x from r<=1/x+1/root, and from x<2/r.
        Word cap=max_final_weight[mask][2];
        Word end=low?2*unit/low:UINT64_MAX;
        if (low>cap) end=std::min(end,unit/(low-cap));
        if (begin>end) return;
        if (end-begin>4096 || end>unit) {
            ++counts.exact_pairs;
            counts.hits+=exact_pair(prefix,begin,end);
            return;
        }
        for (Word x=begin; x<=end; ++x) {
            Word floor_x=unit/x;
            Word tail_high=high-floor_x;
            if (!tail_high) continue;
            Word tail_low=low>floor_x+1?low-floor_x-1:0;
            // Can the remaining interval contain the reciprocal of any integer?
            Word smallest_y=std::max(x+1,(unit+tail_high-1)/tail_high);
            if (tail_low && smallest_y>unit/tail_low) continue;
            int xs=0;
            if(x<drop.size()) xs=drop[x];
            else for(int j=0;j<12;++j) if(x%base_primes[j]==0) xs|=1<<j;
            // Every remaining obligation divides the single denominator y.
            Word p=required_product[(mask & ~xs) | (xs & ~seen)];
            if (tail_low && (smallest_y-1)/p >= (unit/tail_low)/p) continue;
            ++counts.exact_pairs;
            if (exact_pair(prefix,x,x)) ++counts.hits;
        }
        return;
    }
    Word upper=left>=4?fourth_bound:last_small;
    for (Word x=begin; x<=upper; ++x) {
        if (x<=table_end && cell(x,left,mask)<low) break;
        Word head,next,largest;
        int remove;
        if (x+left-1<weight.size()) {
            head=cumulative[x+left-2]-cumulative[x-1]+left-1;
            next=weight[x]; largest=weight[x+left-1]+1; remove=drop[x];
        } else {
            next=unit/x; head=left-1; largest=unit/(x+left-1)+1;
            for (int j=0; j<left-1; ++j) head+=unit/(x+j);
            remove=0;
            for (int j=0; j<12; ++j) if (x%base_primes[j]==0) remove|=1<<j;
        }
        Word tail=std::min(largest,max_final_weight[mask][left]);
        if (head+tail<low) break;
        prefix.push_back(x);
        // A first occurrence forces its prime into the residual denominator.
        // A later occurrence can discharge the obligation. Forgetting it
        // even when it actually survives only weakens the test.
        visit(prefix,total+next,(mask & ~remove) | (remove & ~seen),seen | remove,counts,partition);
        prefix.pop_back();
    }
}

mpq_class least_positive_gap(int bound) {
    // Any prefix ending at the fourth-largest term lies in [cut,bound].
    // Use their common denominator to find the closest sum strictly below 1.
    mpz_class common(1);
    for (int i=cut; i<=bound; ++i)
        mpz_lcm_ui(common.get_mpz_t(),common.get_mpz_t(),i);
    std::vector<mpz_class> w(bound+1), prefix_sum(bound+1);
    for (int i=cut;i<=bound;++i) {
        w[i]=common/i;
        prefix_sum[i]=prefix_sum[i-1]+w[i];
    }
    mpz_class best=common;
    std::function<void(int,int,mpz_class)> visit_gap =
        [&](int start,int slots,mpz_class residual) {
            if (!slots) { if (residual<best) best=residual; return; }
            for (int i=start;i+slots-1<=bound;++i) {
                if (residual-prefix_sum[i+slots-1]+prefix_sum[i-1]>=best) break;
                if (w[i]<residual) visit_gap(i+1,slots-1,residual-w[i]);
            }
        };
    visit_gap(cut,length-3,common);
    mpq_class out(best,common); out.canonicalize();
    return out;
}

int main(int argc,char** argv) {
    if (argc!=4 && argc!=5) return 2;
    if (argc==5 && std::string(argv[4])!="--split-dense") return 2;
    split_dense=argc==5;
    cut=std::stoi(argv[1]); length=std::stoi(argv[2]); int workers=std::stoi(argv[3]);
    if (cut<2 || length<4 || length>48 || workers<1) return 2;
    mpq_class gap(1);
    for (int d=cut; d<cut+length-3; ++d) gap-=mpq_class(1,d);
    mpq_class earlier=gap+mpq_class(1,cut+length-4);
    if (earlier<=0) { std::cerr<<"No four-term gap: no verdict.\n"; return 2; }
    mpz_class fourth=4*earlier.get_den()/earlier.get_num();
    if (fourth>1000000) return 2;
    fourth_bound=fourth.get_ui();
    if (gap<=0) gap=least_positive_gap(fourth_bound);
    // Before the last three terms the residual is at least gap. The first
    // of those three is at most floor(3/gap), so every earlier choice is too.
    mpz_class limit=3*gap.get_den()/gap.get_num();
    if (limit>INT32_MAX) return 2;
    last_small=limit.get_ui(); checkpoint=std::min(24,length-2);
    weight.resize(std::max({fourth_bound,std::min(last_small,16384),table_end+1})+length+1);
    cumulative.resize(weight.size());
    drop.resize(weight.size());
    for (int d=1; d<(int)weight.size(); ++d) {
        weight[d]=unit/d; cumulative[d]=cumulative[d-1]+weight[d];
        for (int j=0; j<12; ++j) if (d%base_primes[j]==0) drop[d]|=1<<j;
    }
    for (int mask=0; mask<masks; ++mask) {
        Word product=1;
        for (int j=0; j<12; ++j) if ((mask>>j)&1) product*=base_primes[j];
        required_product[mask]=product;
        for (int t=2; t<=length; ++t) {
            int bits=63-__builtin_clzll(product);
            Word root=Word(1)<<(bits/t);
            max_final_weight[mask][t]=(unit+root-1)/root;
        }
    }
    make_table();
    Prefix empty;
    Counts initial;
    visit(empty,0,0,0,initial,true);
    Word visited=initial.prefixes, calls=0, hits=0;
    #pragma omp parallel for num_threads(workers) schedule(dynamic) reduction(+:visited,calls,hits)
    for (std::size_t i=0; i<starts.size(); ++i) {
        Prefix p=starts[i]; Word sum=0; int mask=0,seen=0;
        mpz_class b=remainder(p).get_den();
        for (int j=0; j<12; ++j)
            if (mpz_divisible_ui_p(b.get_mpz_t(),base_primes[j])) mask|=1<<j;
        for (int d:p) {
            sum+=unit/d;
            for(int j=0;j<12;++j) if(d%base_primes[j]==0) seen|=1<<j;
        }
        Counts c; visit(p,sum,mask,seen,c,false);
        visited+=c.prefixes; calls+=c.exact_pairs; hits+=c.hits;
    }
    std::cout<<"minimum="<<cut<<" terms="<<length<<" jobs="<<starts.size()
             <<" fourth-last-bound="<<fourth_bound<<" third-last-bound="<<last_small
             <<" prefixes="<<visited<<" exact-pair-calls="<<calls<<" hits="<<hits<<"\n";
    return hits?10:0;
}
