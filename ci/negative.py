"""Each failure must come from the integer checker, not an external process."""
from copy import deepcopy
from check import CASES, target, load, verify, need


def rejects(n, a, base, modify, reason):
    trial = deepcopy(base)
    modify(trial)
    try:
        verify(n, a, trial)
    except ValueError as exc:
        need(str(exc).startswith(reason), f'unexpected failure for {a}: {exc}')
        return
    raise RuntimeError(f'corrupt certificate accepted for {a}')


def check(n, a):
    base = load(n, a)
    need(verify(n, a, base) > target(n), 'positive control')
    rejects(n, a, base, lambda t: t.update(active=0), 'active parameter mismatch')
    rejects(n, a, base, lambda t: t.update(lower=t['lower']+1), 'incorrect reported data')
    rejects(n, a, base, lambda t: t['minima'].update(T=t['minima']['T']+1), 'incorrect reported data')
    rejects(n, a, base, lambda t: t['weights'].update({'spread:2:0': -1}), 'negative spread')
    rejects(n, a, base, lambda t: t['weights'].update({'bound:0:3': -1}), 'negative cap')
    rejects(n, a, base, lambda t: t['weights'].clear(), 'insufficient bound')
    rejects(n, a, base, lambda t: t['weights'].update({'C:2': 10**33}), 'insufficient bound')
    rejects(n, a, base, lambda t: t['weights'].update({'spread:2:44': 1}), 'unexpected keys')
    for name in ('mint', 'maxt'):
        key = f'{name}:4:1'
        rejects(n, a, base, lambda t: t['weights'].update({key: -1}), 'negative outside')
    rejects(n, a, base, lambda t: t['weights'].update({'sig:0:1': 10**33}), 'insufficient bound')
    rejects(n, a, base, lambda t: t['weights'].update({'rank:4': 10**33}), 'insufficient bound')
    rejects(n, a, base, lambda t: t['weights'].update({'n3:1:0:0:0': 10**33}), 'insufficient bound')


    rejects(n, a, base, lambda t: t.update(order=n+1), 'order parameter mismatch')
    rejects(n, a, base, lambda t: t.update(forms=[[-1,0,1,2]]), 'invalid square')
    rejects(n, a, base, lambda t: t.update(forms=[[1,5]+[0]*64]), 'invalid root')
    rejects(n, a, base, lambda t: t.update(forms=[[10**35]+[1]*9]), 'insufficient bound')
    rejects(n, a, base, lambda t: t.update(forms=[[10**35,0]+[1]*64]), 'insufficient bound')


if __name__ == '__main__':
    for n, a in CASES:
        check(n, a)
        print(f'n={n} a={a} passed and 18 corrupt certificates were rejected.')
