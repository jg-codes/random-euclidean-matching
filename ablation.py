"""Exact removals of nonnegative contributions. Does not use any inherited score."""
from verify import Q, FIXED, REFERENCES, sums, need, decimal
for row in sums():
    d=row['dimension']
    m,main,base,repeat=map(Q,FIXED[d])
    ref=Q(REFERENCES[d])
    total=Q(row['exact_directed_sum'])
    triple=Q(row['original_triple'])
    increment=Q(row['partner_increment'])
    reduced=m*(1+main-base)+triple
    with_pairs=reduced+m*repeat
    need(ref<with_pairs<total-increment<total,'lost comparison')
    need((reduced>ref)==(d==3),'unexpected comparison')
    for label,q in [('main minus base plus old triples',reduced),
                    ('also repeated failures',with_pairs),
                    ('also witness overlap',total-increment),
                    ('all terms',total)]:
        print(d,label,decimal(q,12),'above open PR' if q>ref else 'below open PR')
    rejected=Q(row['lower_bound'])+Q(1,10**12)
    need(rejected>total,'failed upward-rounding negative control')
    print(d,'next decimal rejected',decimal(rejected,12))
