// Optional search by the exact number of denominators above a fixed threshold.
// Included after the unrestricted search, which handles the final large terms.
int boundary, big_terms;
unsigned protected_primes;
std::array<U64,masks> max_big_sum;
struct PartitionTask { State state; unsigned forced; };
std::vector<PartitionTask> partition_tasks;

// If p^2 > boundary, any small denominator divisible by p is p*m with p
// coprime to m. Scaling its reciprocal by p gives 1/m modulo p. Test whether
// any nonempty subset of these reciprocals can sum to zero. If none can,
// selecting even one such denominator forces p into the large tail.
unsigned protected_mask(int minimum) {
    unsigned out=0;
    for (int j=0; j<13; ++j) {
        int p=primes[j];
        if (p*p<=boundary) continue;
        std::vector<bool> reached(p);
        for (int d=((minimum+p-1)/p)*p; d<=boundary; d+=p) {
            int m=d/p, inv=1;
            while ((m*inv)%p!=1) ++inv;
            auto next=reached;
            next[inv]=true;
            for (int z=0; z<p; ++z) if (reached[z]) next[(z+inv)%p]=true;
            reached.swap(next);
        }
        if (!reached[0]) out|=1u<<j;
    }
    return out;
}

void small_search(State& s, unsigned forced, Counts& count, bool partition) {
    if (solved.load(std::memory_order_relaxed)) return;
    if (partition && s.used==split) { partition_tasks.push_back({s,forced}); return; }
    ++count.nodes;
    int small=terms-big_terms-s.used;
    U64 low=s.high>U64(s.used)?s.high-s.used:0;
    if ((!big_terms && forced) || s.lower+small-1>boundary) return;
    if (!small) {
        if (big_terms && !s.high) return;
        if (low>max_big_sum[forced]) return;
        if (big_terms<2) {
            unsigned overall=forced|s.once;
            if (!big_terms && overall) return;
            U64 p=prime_product[overall];
            if (big_terms && low && (scale/low)/p < (std::max<U64>(boundary+1,(scale+s.high-1)/s.high)+p-1)/p) return;
            ++count.exact;
            mpq_class r=residual(s);
            if (big_terms ? !(r>0 && r.get_num()==1 && r.get_den()>boundary) : r!=0) return;
            if (!solved.exchange(true)) {
                std::cout<<"WITNESS";
                for (int i=0;i<s.used;++i) std::cout<<' '<<s.path[i];
                if (big_terms) std::cout<<' '<<r.get_den();
                std::cout<<std::endl;
            }
        } else {
            State tail=s;
            tail.lower=boundary+1;
            tail.once|=forced;
            search(tail,count,false);
        }
        return;
    }
    U64 min_after=cumulative[boundary]-cumulative[boundary-small+1];
    if (s.high<=min_after) return;
    U64 slack=s.high-min_after;
    U64 start=std::max<U64>(s.lower,(scale+slack-1)/slack);
    for (int x=int(std::min<U64>(start,boundary+1)); x<=boundary-small+1; ++x) {
        U64 high_small=cumulative[x+small-1]-cumulative[x-1]+small;
        if (high_small+max_big_sum[forced]<low) break;
        unsigned new_forced=forced|(protected_primes&divides[x]);
        if ((!big_terms && new_forced) || high_small+max_big_sum[new_forced]<low) continue;
        U64 old_high=s.high;
        unsigned old_seen=s.seen, old_once=s.once;
        int old_lower=s.lower;
        s.path[s.used++]=x;
        s.lower=x+1; s.high-=floor_unit[x];
        s.once=(old_once&~divides[x])|(divides[x]&~old_seen);
        s.seen|=divides[x];
        small_search(s,new_forced,count,partition);
        --s.used; s.lower=old_lower; s.high=old_high; s.seen=old_seen; s.once=old_once;
        if (solved.load(std::memory_order_relaxed)) return;
    }
}

int partition_search(State s,int threads,int threshold,int above) {
    if (threshold<s.lower || threshold>=table_size || above<0 || above>terms) return 2;
    boundary=threshold; big_terms=above; protected_primes=protected_mask(s.lower);
    int base=boundary+1;
    for (unsigned m=0;m<masks;++m) {
        if (!above) continue;
        U64 head=cumulative[base+above-2]-cumulative[base-1]+above-1;
        U64 tail=floor_unit[base+above-1]+1;
        U128 num=U128(scale)*consecutive_product[base][above-1];
        U64 den=prime_product[m];
        U128 bound=(num+den-1)/den;
        max_big_sum[m]=head+U64(std::min<U128>(tail,bound));
    }
    split=std::min(16,terms-above);
    Counts initial;
    small_search(s,0,initial,true);
    U64 nodes=initial.nodes, exact=initial.exact, wide=initial.wide;
    #pragma omp parallel for num_threads(threads) schedule(dynamic) reduction(+:nodes,exact,wide)
    for (std::size_t i=0;i<partition_tasks.size();++i) {
        auto task=partition_tasks[i];
        Counts c; small_search(task.state,task.forced,c,false);
        nodes+=c.nodes; exact+=c.exact; wide+=c.wide;
    }
    std::cout<<"minimum="<<s.lower<<" terms="<<terms<<" threshold="<<boundary<<" above="<<above
             <<" found="<<solved<<" prefixes="<<nodes<<" exact="<<exact<<" wide="<<wide<<std::endl;
    return solved?10:0;
}
