// For a/b = 1/x + 1/y, (ax-b)(ay-b) = b^2. For a wide x interval,
// find a divisor u of b^2 in [a*lo-b,a*hi-b] with u = -b (mod a).
// Split the prime powers into two groups. Look up matching residues rather
// than enumerating the Cartesian product. An unhandled input uses direct scan.
enum class PairDecision { skip, absent, present };
struct DivisorAxis {
    unsigned long prime;
    unsigned exponent;
};
struct DivisorEntry {
    mpz_class residue,value;
    bool operator<(const DivisorEntry& other) const {
        return residue==other.residue?value<other.value:residue<other.residue;
    }
};

bool pair_axes(const mpz_class& b, std::vector<DivisorAxis>& axes) {
    static const std::vector<int> primes_to_test=[] {
        std::vector<int> out;
        for (int p=2;p<=10000;++p) {
            bool prime=true;
            for (int q:out) {
                if (q*q>p) break;
                if (p%q==0) { prime=false; break; }
            }
            if (prime) out.push_back(p);
        }
        return out;
    }();
    mpz_class rem=b;
    for (int p:primes_to_test) {
        if (rem<unsigned(p*p)) break;
        unsigned power=0;
        while (mpz_divisible_ui_p(rem.get_mpz_t(),p)) {
            mpz_divexact_ui(rem.get_mpz_t(),rem.get_mpz_t(),p); ++power;
        }
        if (power) axes.push_back({static_cast<unsigned long>(p),2*power});
    }
    // If two prime factors remained, the loop above tested the smaller
    // unless their product exceeds 10000^2.
    if (rem>100000000UL) return false;
    if (rem!=1) axes.push_back({rem.get_ui(),2});
    return true;
}

std::vector<DivisorEntry> divisor_group(const std::vector<DivisorAxis>& axes,
                                        const mpz_class& a,const mpz_class& cap,bool inverse) {
    std::vector<DivisorEntry> list{{mpz_class(1)%a,1}};
    for (auto axis:axes) {
        mpz_class multiplier=axis.prime;
        if (inverse && a>1) mpz_invert(multiplier.get_mpz_t(),multiplier.get_mpz_t(),a.get_mpz_t());
        auto old=list.size();
        for (std::size_t i=0;i<old;++i) {
            auto d=list[i];
            for (unsigned j=0;j<axis.exponent;++j) {
                d.value*=axis.prime;
                if (d.value>cap) break;
                d.residue=(d.residue*multiplier)%a;
                list.push_back(d);
            }
        }
    }
    return list;
}

PairDecision pair_by_divisors(const mpz_class& a,const mpz_class& b,const mpz_class& lo,
                             const mpz_class& hi,mpz_class& x,mpz_class& y) {
    if (hi-lo<50000) return PairDecision::skip;
    std::vector<DivisorAxis> axes, left, right;
    if (!pair_axes(b,axes)) return PairDecision::skip;
    std::sort(axes.begin(),axes.end(),[](auto u,auto v){return u.exponent>v.exponent;});
    unsigned long left_size=1,right_size=1;
    for (auto axis:axes) {
        bool use_left=left_size<=right_size;
        auto& size=use_left?left_size:right_size;
        if (size>1000000UL/(1+axis.exponent)) return PairDecision::skip;
        size*=1+axis.exponent;
        (use_left?left:right).push_back(axis);
    }
    if (4*(left_size+right_size)>hi-lo) return PairDecision::skip;
    mpz_class minimum=a*lo-b,maximum=a*hi-b, target=(-b)%a;
    if (target<0) target+=a;
    auto lhs=divisor_group(left,a,maximum,false);
    auto rhs=divisor_group(right,a,maximum,true);
    std::sort(lhs.begin(),lhs.end());
    for (const auto& d:rhs) {
        DivisorEntry key{(target*d.residue)%a,(minimum+d.value-1)/d.value};
        auto it=std::lower_bound(lhs.begin(),lhs.end(),key);
        if (it==lhs.end() || it->residue!=key.residue || it->value*d.value>maximum) continue;
        x=(it->value*d.value+b)/a;
        mpz_class denominator=a*x-b, numerator=b*x;
        if (x<lo || x>hi || !mpz_divisible_p(numerator.get_mpz_t(),denominator.get_mpz_t()))
            throw std::logic_error("invalid divisor match");
        y=numerator/denominator;
        return PairDecision::present;
    }
    return PairDecision::absent;
}
