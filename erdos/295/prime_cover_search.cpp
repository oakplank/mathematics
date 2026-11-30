// Search distinct reciprocal sums equal to one. Build with g++ -O3 -std=c++17
// prime_cover_search.cpp -lgmpxx -lgmp. Arguments: minimum length boundary tail-size.
// Several simultaneous processes may check different tail sizes.
#include <gmpxx.h>
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

using Word=unsigned long;
static_assert(sizeof(Word)==8);
constexpr Word unit=1UL<<51;
Word ceil_div(Word a,Word b) { return a/b+(a%b!=0); }
Word capped_product(Word a,Word b) { return a>unit/b ? unit : a*b; }
int minimum_d,terms,boundary,tail_size;
int shard_index=0,shard_count=1;
Word tickets=0;
std::vector<unsigned> moduli;
std::vector<Word> products;
std::vector<Word> path;
Word small_nodes=0,tail_nodes=0,large_pairs=0,exact_tests=0,hits=0;
struct Option { std::vector<Word> denominators; unsigned required; Word down; };
struct Group { std::vector<Option> options; std::vector<Word> members; };
std::vector<Group> groups;
std::vector<std::vector<Word>> suffix_lo,suffix_hi;
mpq_class residual() {
    mpq_class out(1);
    for (Word d:path) out-=mpq_class(1,d);
    return out;
}
mpz_class checked_inverse(const mpz_class& v,const mpz_class& modulus) {
    mpz_class inverse;
    if (!mpz_invert(inverse.get_mpz_t(),v.get_mpz_t(),modulus.get_mpz_t()))
        throw std::logic_error("non-invertible divisor");
    return inverse;
}
// For a/b=1/x+1/y, (ax-b)(ay-b)=b^2. Enumerate every divisor t=ax-b
// below b with t=-b mod a. Split prime powers into two sets to join by residue.
Word exact_pairs(Word first) {
    ++large_pairs;
    mpq_class r=residual();
    if (r<=0) return 0;
    mpz_class a=r.get_num(),b=r.get_den();
    mpz_class lower=b/a+1,upper=(2*b-1)/a;
    if (first>lower) lower=first;
    if (upper<lower) return 0;
    // Since ax-b divides bx and is coprime to a, it divides x^2.
    if (a>2*upper) {
        mpz_class disc=a*a-4*b;
        if (disc>0) {
            mpz_class root;
            mpz_sqrt(root.get_mpz_t(),disc.get_mpz_t());
            mpz_class bound=(a-root)/2;
            if (bound<upper) upper=bound;
        }
    }
    Word count=0;
    if (upper-lower<4096) {
        for (mpz_class x=lower;x<=upper;++x) {
            mpz_class v=a*x-b, num=b*x;
            count+=mpz_divisible_p(num.get_mpz_t(),v.get_mpz_t())!=0;
        }
        return count;
    }
    std::map<Word,int> powers;
    mpz_class remaining=b;
    for (Word d:path) {
        for (Word p=2;p<=d/p;++p) {
            if (d%p) continue;
            while (d%p==0) d/=p;
            while (mpz_divisible_ui_p(remaining.get_mpz_t(),p)) {
                ++powers[p];remaining/=p;
            }
        }
        if (d>1) while(mpz_divisible_ui_p(remaining.get_mpz_t(),d)) {
            ++powers[d];remaining/=d;
        }
    }
    if (remaining!=1) throw std::logic_error("incomplete factorization");
    mpz_class tlo=a*lower-b,thi=a*upper-b;
    std::vector<mpz_class> side[2]={{1},{1}};
    for (auto [p,e]:powers) {
        auto& items=side[side[0].size()>side[1].size()];
        auto initial=items.size();
        mpz_class power=1;
        for (int j=1;j<=2*e;++j) {
            power*=p;
            for (std::size_t i=0;i<initial;++i)
                if (items[i]*power<=thi) items.push_back(items[i]*power);
        }
    }
    std::map<mpz_class,std::vector<mpz_class>> by_residue;
    for (const auto& v:side[1]) by_residue[v%a].push_back(v);
    for (auto& item:by_residue) std::sort(item.second.begin(),item.second.end());
    for (const auto& u:side[0]) {
        mpz_class want=0;
        if (a!=1) want=((a-b%a)*checked_inverse(u,a))%a;
        auto pos=by_residue.find(want);
        if (pos==by_residue.end()) continue;
        const auto& values=pos->second;
        mpz_class lo=(tlo+u-1)/u,hi=thi/u;
        count+=std::upper_bound(values.begin(),values.end(),hi)-
               std::lower_bound(values.begin(),values.end(),lo);
    }
    return count;
}
// Each qualifying prime power must divide a tail denominator. Assign it to any
// one that it divides. Assigned powers in one slot have coprime product P;
// the denominator is at least ceil(start/P)*P. Unassigned slots contain
// distinct denominators, whose sum is maximized by the first available ones.
struct Cover {
    int shift,nbits,mask;
    std::vector<std::vector<Word>> bounds;
    void prepare(int lower_bit,int count,const std::vector<int>& grid) {
        shift=lower_bit; nbits=count; mask=(1<<count)-1;
        int width=1<<count;
        for (int start:grid) {
            std::vector<Word> slot(width);
            for (int m=1;m<width;++m) {
                Word prod=products[unsigned(m)<<shift];
                slot[m]=ceil_div(unit,ceil_div(start,prod)*prod);
            }
            std::vector<Word> result(width*(tail_size+1));
            std::vector<Word> previous(width),current(width);
            for (int k=0;k<=std::min(count,tail_size);++k) {
                if (k>0) {
                    std::fill(current.begin(),current.end(),0);
                    for (int m=1;m<width;++m) {
                        if (__builtin_popcount(unsigned(m))<k) continue;
                        for (int sub=m;sub;sub=(sub-1)&m) {
                            if (!(sub&(m&-m))) continue;
                            if (k==1 ? sub!=m : previous[m^sub]==0) continue;
                            current[m]=std::max(current[m],slot[sub]+previous[m^sub]);
                        }
                    }
                    previous.swap(current);
                }
                Word free_sum=0;
                for (int r=k;r<=tail_size;++r) {
                    for (int m=0;m<width;++m) {
                        if ((!k&&m) || (k&&!previous[m])) continue;
                        Word& val=result[r*width+m];
                        val=std::max(val,free_sum+previous[m]);
                    }
                    free_sum+=ceil_div(unit,start+r-k);
                }
            }
            bounds.push_back(std::move(result));
        }
    }
    Word get(int grid,int r,unsigned m) const {
        return bounds[grid][(r<<nbits)+((m>>shift)&mask)];
    }
};
Cover first_cover,second_cover;
std::vector<int> grid;
std::vector<int> grid_lookup;
Word cover(int g,int r,unsigned m) {
    return std::min(first_cover.get(g,r,m),second_cover.get(g,r,m));
}
unsigned covered(Word d,unsigned mask) {
    for(unsigned b=mask;b;b&=b-1) {
        unsigned bit=__builtin_ctz(b);
        if(d%moduli[bit]==0) mask^=1u<<bit;
    }
    return mask;
}
std::vector<unsigned> remove_mask;
unsigned remaining_mask(Word d,unsigned mask) {
    return d<remove_mask.size()?mask&~remove_mask[d]:covered(d,mask);
}
Word reciprocal_bound(Word x,int count) {
    Word sum=0;
    for (int j=0;j<count;++j) sum+=ceil_div(unit,x+j);
    return sum;
}
void pair_search(Word next,Word high,Word low,unsigned mask) {
    if (!low || low<unit/20000000) { hits+=exact_pairs(next);return; }
    Word lo=std::max(next,unit/high+1),hi=(2*unit)/low;
    if (lo>hi) return;
    // The coprime powers divide xy. For x<=hi this gives
    // 1/y <= hi/product, and yields a cheap bound before assigning powers.
    Word p=products[mask];
    if (p>hi) {
        unsigned __int128 numerator=static_cast<unsigned __int128>(unit)*hi;
        Word cap=Word((numerator+p-1)/p);
        if (low>cap) hi=std::min(hi,unit/(low-cap));
        if (lo>hi) return;
    }
    auto test_x=[&](Word x,Word py) {
        Word upper_gap=high-unit/x;
        if (!upper_gap) return;
        Word low_gap=low>ceil_div(unit,x)?low-ceil_div(unit,x):0;
        Word min_y=std::max(x+1,ceil_div(unit,upper_gap));
        if (low_gap && ceil_div(min_y,py)>unit/low_gap/py) return;
        ++exact_tests;
        path.push_back(x);
        mpq_class value=residual();path.pop_back();
        if (value>0 && value.get_num()==1 && value.get_den()>x) ++hits;
    };
    if (hi-lo<=128 || hi-lo<=(1UL<<__builtin_popcount(mask))) {
        for (Word x=lo;x<=hi;++x) test_x(x,products[remaining_mask(x,mask)]);
        return;
    }
    if (hi-lo>8192 && __builtin_popcount(mask)<4) { hits+=exact_pairs(next);return; }
    // Partition by precisely the required moduli dividing x, so each pair
    // is counted once. y must absorb all remaining moduli.
    for(unsigned sub=mask;;sub=(sub-1)&mask) {
        Word px=products[sub],py=products[mask^sub],end=hi;
        Word max_y_weight=ceil_div(unit,py);
        if (low>max_y_weight) end=std::min(end,unit/(low-max_y_weight));
        for (Word x=ceil_div(lo,px)*px;x<=end;x+=px) {
            if (remaining_mask(x,mask)!=(mask^sub)) continue;
            test_x(x,py);
        }
        if(!sub) break;
    }
}
void tail(Word next,int slots,Word down,unsigned mask) {
    ++tail_nodes;
    if (down>=unit && slots>0) return;
    if (!slots) { if (!mask && down<=unit && down+terms>=unit && residual()==0) ++hits;return; }
    Word high=unit-down,low=high>path.size()?high-path.size():0;
    if (slots==1) {
        Word p=products[mask];
        Word min_y=std::max(next,ceil_div(unit,high));
        if (low && ceil_div(min_y,p)>unit/low/p) return;
        ++exact_tests;
        mpq_class r=residual();
        if (r>0 && r.get_num()==1 && r.get_den()>=next) ++hits;
        return;
    }
    if (slots==2) { pair_search(next,high,low,mask);return; }
    Word begin=std::max(next,unit/high+1);
    if (!low || Word(slots)*unit/low>500000000) {
        throw std::runtime_error("interior range exceeded supported work limit; incomplete");
    }
    Word end=Word(slots)*unit/low;
    for (Word x=begin;x<=end;++x) {
        int g=x<grid_lookup.size()?grid_lookup[x]:int(grid.size())-1;
        if (cover(g,slots,mask)<low || reciprocal_bound(x,slots)<low) break;
        Word new_down=down+unit/x;
        unsigned new_mask=remaining_mask(x,mask);
        Word new_low=unit-new_down;
        if (new_low>path.size()+1 && cover(g,slots-1,new_mask)<new_low-path.size()-1) continue;
        path.push_back(x);tail(x+1,slots-1,new_down,new_mask);path.pop_back();
    }
}
void small(int idx,int slots,Word down,unsigned mask) {
    ++small_nodes;
    if (slots<0 || slots>=int(suffix_hi[idx].size())) return;
    if (down+suffix_lo[idx][slots]>unit) return;
    if (down+path.size()+suffix_hi[idx][slots]+cover(0,tail_size,mask)<unit) return;
    if (shard_count>1 && idx==std::min<int>(12,groups.size()) &&
        tickets++%shard_count!=unsigned(shard_index)) return;
    if (idx==int(groups.size())) { tail(boundary+1,tail_size,down,mask);return; }
    for (auto& choice:groups[idx].options) {
        auto size=path.size();
        path.insert(path.end(),choice.denominators.begin(),choice.denominators.end());
        small(idx+1,slots-int(choice.denominators.size()),down+choice.down,mask|choice.required);
        path.resize(size);
    }
}
void prepare() {
    std::vector<bool> assigned(boundary+1);
    // Pairwise coprime prime powers, each pair with product above boundary.
    // Every small multiple belongs to one group. The reduced denominator of
    // the group sum decides if that power must occur again in the tail.
    for (unsigned q:{11,13,17,19,23,25,27,29,31,32,37,41,43,47,49,53,59,61,67,71,73}) {
        if (q>unsigned(boundary)) continue;
        Group group;
        for (int d=minimum_d;d<=boundary;++d) if (d%q==0) {
            if(assigned[d]) throw std::runtime_error("overlapping moduli");
            assigned[d]=true;group.members.push_back(d);
        }
        if (group.members.empty()) continue;
        if (moduli.size()>=20) throw std::runtime_error("too many moduli");
        unsigned bit=1u<<moduli.size();moduli.push_back(q);
        for (unsigned s=0;s<(1u<<group.members.size());++s) {
            Option opt{{},0,0};mpq_class sum(0);
            for (unsigned j=0;j<group.members.size();++j) if ((s>>j)&1) {
                Word d=group.members[j];opt.denominators.push_back(d);
                opt.down+=unit/d;sum+=mpq_class(1,d);
            }
            if (mpz_divisible_ui_p(sum.get_den().get_mpz_t(),q)) opt.required=bit;
            group.options.push_back(std::move(opt));
        }
        groups.push_back(std::move(group));
    }
    products.resize(1u<<moduli.size(),1);
    for(unsigned m=1;m<products.size();++m)
        products[m]=capped_product(products[m&(m-1)],moduli[__builtin_ctz(m)]);
    for (int d=minimum_d;d<=boundary;++d) if(!assigned[d]) {
        Word w=d;groups.push_back({{{{},0,0},{{w},0,unit/w}},{w}});
    }
    std::sort(groups.begin(),groups.end(),[](const Group& a,const Group& b){
        return a.members.front()<b.members.front();
    });
    std::vector<Word> free;
    suffix_lo.resize(groups.size()+1);suffix_hi.resize(groups.size()+1);
    for(int i=int(groups.size());i>=0;--i) {
        std::sort(free.begin(),free.end());
        suffix_lo[i]={0};suffix_hi[i]={0};
        for(std::size_t j=0;j<free.size();++j) {
            suffix_lo[i].push_back(suffix_lo[i].back()+unit/free[free.size()-j-1]);
            suffix_hi[i].push_back(suffix_hi[i].back()+ceil_div(unit,free[j]));
        }
        if(i) free.insert(free.end(),groups[i-1].members.begin(),groups[i-1].members.end());
    }
    for(int d=boundary+1;d<4096;d+=std::max(1,d/8)) grid.push_back(d);
    grid_lookup.resize(4096);int g=0;
    for(int i=0;i<4096;++i) {
        if(g+1<int(grid.size())&&grid[g+1]<=i)++g;
        grid_lookup[i]=g;
    }
    int n=moduli.size(),split=(n+1)/2;
    first_cover.prepare(0,split,grid);second_cover.prepare(split,n-split,grid);
    remove_mask.resize(65536);
    for(unsigned d=1;d<remove_mask.size();++d)
        for(unsigned j=0;j<moduli.size();++j)
            if(d%moduli[j]==0) remove_mask[d]|=1u<<j;
}
int main(int argc,char** argv) {
    if(argc==2 && std::string(argv[1])=="--pair") {
        Word first,d;
        if (!(std::cin>>first) || !first) return 2;
        while (std::cin>>d) {
            if (!d) return 2;
            path.push_back(d);
        }
        if (!std::cin.eof()) return 2;
        std::cout<<exact_pairs(first)<<"\n";
        return 0;
    }
    if(argc!=5 && argc!=7) return 2;
    minimum_d=std::stoi(argv[1]);terms=std::stoi(argv[2]);boundary=std::stoi(argv[3]);tail_size=std::stoi(argv[4]);
    if(minimum_d<2||minimum_d>boundary||boundary>75||terms<1||terms>50||tail_size<0||tail_size>terms)
        return 2;
    if(argc==7) {
        shard_index=std::stoi(argv[5]);shard_count=std::stoi(argv[6]);
        if (shard_index<0||shard_index>=shard_count) return 2;
    }
    auto start=std::chrono::steady_clock::now();
    prepare();small(0,terms-tail_size,0,0);
    std::cout<<"minimum="<<minimum_d<<" length="<<terms<<" boundary="<<boundary<<" above="<<tail_size
             <<" shard="<<shard_index<<"/"<<shard_count<<" hits="<<hits<<" small_nodes="<<small_nodes<<" tail_nodes="<<tail_nodes
             <<" exact_tests="<<exact_tests<<" exact_pairs="<<large_pairs
             <<" seconds="<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<std::endl;
}
