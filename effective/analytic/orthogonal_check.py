"""按单个素数复核固定路径的条件概率及正交计算。"""
from fractions import Fraction as F
from itertools import product

def through(history, d, V):
    # -1 表示未活动。终点只有常数分量。
    const, vec = F(1), [F(0)]*d
    for a, b in zip(history[-2::-1], history[:0:-1]):
        if a != -1:
            if b != -1:
                const *= int(a == b)
            else:
                const += vec[a]
            vec = [F(0)]*d
        elif b != -1:
            value = const / V
            const = value / d
            vec = [value*int(i == b)-const for i in range(d)]
            assert not sum(vec)
    if history[0] != -1:
        const /= V*d
    return const

def direct(history, d, V):
    intervals = int(history[0] != -1) + sum(
        x == -1 and y != -1 for x, y in zip(history,history[1:]))
    return sum(all(x in (-1,i) for x in history) for i in range(d)) / (V**intervals*d)

def check():
    runs = 0
    for d,V in [(4,F(7,10)),(6,F(1,4))]:
        for history in product(range(-1,d),repeat=5):
            assert through(history,d,V) == direct(history,d,V)
            runs += 1
        # 激发源无序、活动目标的带权伴随与两条真空权。
        A = 1/(V*d)
        D = F(1,d)
        assert D/A/V == 1
        assert A/D == 1/V
        assert A*1/A == 1
    print('checked',runs,'one-prime histories')

if __name__ == '__main__':
    check()

