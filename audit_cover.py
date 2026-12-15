from fractions import Fraction
from math import factorial
from pathlib import Path


def check(condition, message):
    if not condition:
        raise ValueError(message)


def audit(text):
    sigma = Fraction(7395,100000)
    gap = Fraction(909,10000)
    exponential = Fraction(1126,10**10)
    check(sigma > Fraction(1,16) and sigma*16/13 > gap, 'contour')
    check(exponential*sum(Fraction(16**degree,factorial(degree)) for degree in range(41))>1,
          'wall exponential')
    check(4*exponential/gap+3*exponential**4/(8*gap**2)<Fraction(5,10**6), 'wall integral')
    check(Fraction(5,10**6)+4*Fraction(9,10**6)**2<Fraction(9,10**6), 'wall exit')
    check(Fraction(9,10**6)<Fraction.from_float(1e-5), 'initial pad')
    check(Fraction(1,2**17*factorial(17))<Fraction.from_float(5e-20), 'real series')
    check(Fraction(2,2**12*factorial(12))<Fraction.from_float(1.1e-12), 'complex series')
    remaining = {}
    for block in range(1,13):
        for column in range(32):
            rows = 64 if block in (8,9,10,11) and column == 10 else 1
            for row in range(rows):
                remaining[block,column,row] = rows
    total = leaves = deepest = 0
    minimum = None
    for line in text.splitlines():
        status,block,column,row,mesh,units,count,depth,margin = line.split()
        key = int(block),int(column),int(row)
        check(status == 'PASS' and key in remaining, line)
        rows = remaining.pop(key)
        check(1 <= int(mesh) <= 3, line)
        check(int(units)*rows == 4**15, line)
        check((6 if rows == 64 else 0) <= int(depth) <= 15, line)
        check(rows <= int(count) <= 4**int(depth)//rows, line)
        check((int(count)-rows)%3 == 0, line)
        check(0 < float(margin) < float('inf') and Fraction(margin)>0, line)
        total += int(units)
        leaves += int(count)
        deepest = max(deepest,int(depth))
        minimum = Fraction(margin) if minimum is None else min(minimum,Fraction(margin))
    check(len(text.splitlines()) == 636 and not remaining and total == 384*4**15, 'incomplete partition')
    print('Partition only: 636/636 tasks,',total,'units,',leaves,'leaves, depth',deepest,'minimum',minimum,flush=True)


if __name__ == '__main__':
    audit(Path(__file__).with_name('cover.txt').read_text())
