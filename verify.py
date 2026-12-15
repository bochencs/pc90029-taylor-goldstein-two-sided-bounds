import argparse
import json
import os
from fractions import Fraction
from math import comb
from pathlib import Path

from flint import acb, acb_series, arb, ctx


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def profile(free):
    scale = arb(48).tanh()
    moments = []
    for degree in range(8):
        def integrand(point, analytic):
            flow = (4*point).tanh()
            return point**2 * (1-flow**2) * (flow/scale)**(2*degree)

        value = sum(acb.integral(integrand, start, start+1,
                                 abs_tol=arb('1e-57'), rel_tol=arb('1e-57'))
                    for start in range(12))
        require(value.is_finite() and value.imag.contains(0), 'moment integral')
        moments.append(value.real)
    mass = sum(term/(2*index+1) for index, term in enumerate(free, 2))
    second = sum(term*moment for term, moment in zip(free, moments[2:]))
    determinant = moments[1]-moments[0]/3
    require(determinant > 0, 'moment determinant')
    slope = (moments[0]*mass-second)/determinant
    return [1-mass-slope/3, slope, *free]


def envelope(coefficients):
    bounds = [(Fraction(str(term.lower().fmpq())), Fraction(str(term.upper().fmpq())))
              for term in coefficients]
    def controls(side):
        return [sum(bounds[index][side]*comb(row,index)/comb(7,index)
                    for index in range(row+1)) for row in range(8)]

    def bisect(row):
        left, right = [], []
        while row:
            left.append(row[0])
            right.append(row[-1])
            row = [(first+second)/2 for first,second in zip(row,row[1:])]
        return left, right[::-1]

    def check(low, high, depth):
        if min(low) > Fraction(1,2) and max(high) < Fraction(3,2):
            return 1
        require(depth < 45, 'envelope unresolved')
        return sum(check(first, second, depth+1)
                   for first, second in zip(bisect(low),bisect(high)))

    return check(controls(0), controls(1), 0)


def disk_flow(center, radius):
    base = center.tanh()
    tangent = radius.tan()
    require(tangent < 1, 'disk too wide')
    spread = (1-base**2)*tangent/(1-abs(base)*tangent)
    return acb(base+arb(0,spread),arb(0,spread))


def potential(flow, sharp, speed, wave, coefficients):
    argument = (sharp/arb(48).tanh())**2
    if isinstance(argument, acb):
        anchor = argument.real.mid()
        coefficients = [sum(coefficients[degree]*comb(degree,index)*anchor**(degree-index)
                            for degree in range(index,8)) for index in range(8)]
        argument -= anchor
    polynomial = coefficients[-1]
    for term in coefficients[-2::-1]:
        polynomial = argument*polynomial+term
    density = (1-sharp**2)*polynomial/2
    gap = flow-speed
    if isinstance(gap, acb):
        require(abs(gap)>0, 'critical point in disk enclosure')
    curvature = -2*flow*(1-flow**2)
    return wave**2+curvature/gap-density/gap**2, curvature/gap**2-2*density/gap**3


def advance(state, values, variation, step, tail):
    field, derivative, sensitivity, mixed = state
    first, second = [field, derivative], [sensitivity, mixed]
    for index in range(ctx.cap-2):
        divisor = (index+1)*(index+2)
        first.append(sum(values[pos]*first[index-pos] for pos in range(index+1))/divisor)
        second.append(sum(values[pos]*second[index-pos]+variation[pos]*first[index-pos]
                          for pos in range(index+1))/divisor)

    def evaluate(series):
        value = gradient = acb(0)
        for index in range(len(series)-1,0,-1):
            value = value*step+series[index]
            gradient = gradient*step+index*series[index]
        pad = acb(arb(0,tail),arb(0,tail))
        return value*step+series[0]+pad, gradient+pad

    return (*evaluate(first), *evaluate(second))


def shoot(speed, wave, coefficients):
    state = tuple(map(acb,[0,1,0,0]))
    for start, stop, rate in [(-12,-1,64),(-1,1,512),(1,12,64)]:
        step = arb(1)/rate
        radius = 8*step
        for index in range(start*rate,stop*rate):
            center = index*step
            bound, change = potential(disk_flow(center,radius),disk_flow(4*center,4*radius),
                                      speed,wave,coefficients)
            norm = max(arb(1),(bound.abs_upper()+change.abs_upper()/64).upper())
            maximum = max(entry.abs_upper() for entry in state)*(radius*norm).exp()
            tail = maximum*8/(7*8**(ctx.cap-1))
            require(tail.is_finite() and tail < arb('1e-24'), f'disk tail at {center}: {tail}')
            variable = acb_series([center,1])
            flow, sharp = (2*variable).exp(), (8*variable).exp()
            values, change = potential((flow-1)/(flow+1),(sharp-1)/(sharp+1),
                                       speed,wave,coefficients)
            state = advance(state,values.coeffs(),(change/64).coeffs(),step,tail)
    return state[0],64*state[2]


def validate(nearby=False):
    ctx.prec = 256
    ctx.cap = 46
    filename = 'nearby.json' if nearby else 'certificate.json'
    data = json.loads(Path(__file__).with_name(filename).read_text())
    require(len(data['free']) == 6, 'degree')
    coefficients = profile([arb(str(Fraction(term))) for term in data['free']])
    print('Dependent coefficients:', *coefficients[:2])
    print('Bernstein leaves:', envelope(coefficients), flush=True)
    wave, real, imag, radius = [arb(str(Fraction(data[key])))
                                for key in ('k','real','imag','radius')]
    require(wave >= arb('3/20') and wave <= arb('4/5') and imag > radius > 0, 'domain')
    center = acb(real,imag)
    offset = acb(arb(0,radius),arb(0,radius))
    residual, slope = shoot(center,wave,coefficients)
    print('Center residual:',residual,flush=True)
    _, slopes = shoot(center+offset,wave,coefficients)
    inverse = (1/slope).mid()
    error = 1-inverse*slopes
    image = -inverse*residual+error*offset
    print('Contraction bound:',abs(error.real)+abs(error.imag))
    print('Image offset:',image)
    require(abs(inverse)>0 and abs(error.real)+abs(error.imag)<1, 'contraction')
    require(abs(image.real)<radius and abs(image.imag)<radius, 'inclusion')
    growth = wave*(imag-radius)
    print('Growth floor:',growth)
    if nearby:
        require(abs(real-arb('0.352538585663'))+radius < arb('2e-21') and
                abs(wave-arb('0.636702537537')) < arb('1e-25'), 'location')
        require(growth>arb('0.07345004624369370867') and
                wave*(imag+radius)<arb('0.07345004624369370869'), 'nearby growth')
    else:
        require(growth>arb('0.07363524500071188'), 'growth')


def main():
    parser = argparse.ArgumentParser()
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--nearby', action='store_true', help='check the diagnostic mode only')
    mode.add_argument('--all', action='store_true', help='check both modes and replay the upper proof')
    args = parser.parse_args()
    validate(args.nearby)
    if args.all:
        from upper import replay
        validate(True)
        replay(int(os.environ.get('WORKERS','4')))
    print('PASS')


if __name__ == '__main__':
    main()
