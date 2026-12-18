from sympy import *
from collections import defaultdict
from time import perf_counter
import ast


t0 = Symbol('t0')
t1 = Symbol('t1')

# pdcode is a list of lists, e.g., data3_1 = [[1,5,2,4],[3,1,4,6],[5,3,6,2]]

def relabel(pdcode):
    labels = sorted(set(x for crossing in pdcode for x in crossing))
    reindex = {old: new+1 for new, old in enumerate(labels)}
    new_pd = [list(reindex[x] for x in crossing) for crossing in pdcode]
    return new_pd

def expectation(A,B, c, signs):
    x = symbols(f'x0:{c}')
    y = symbols(f'y0:{c}')

    termsA = Poly(A,*x).terms()
    termsB = Poly(B,*y).terms()

    coeffs = defaultdict(int)
    for powersA, coeffA in termsA:
        for powersB, coeffB in termsB:
            p, q = 0, 0
            for i in range(c):
                if powersA[i] == 1 and powersB[i] == 0:
                    p += signs[i]
                elif powersA[i] == 0 and powersB[i] == 1:
                    q += signs[i]
            coeffs[(p,q)] += coeffA*coeffB
    LG = Add(*[coeff*t0**p*t1**q for (p,q), coeff in coeffs.items() if coeff])
    return LG

class PDLink:
    def __init__(self, pdcode):
        self.pdcode = relabel(pdcode)
        self.arcs = self.get_arcs()
        self.components = self.get_components()
        self.num_components = len(self.components)
        self.split_detected = False
        self.signs = self.get_signs()
        self.arc_root_edge = self.get_arc_root_edge()
        self.underarc_target_edge = self.get_underarc_target_edge()

    def get_arcs(self):
        arcs = {}
        for k, x in enumerate(self.pdcode):
            for i, label in enumerate(x):
                arcs.setdefault(label, []).append((k, i))
        return arcs

    def arc_complement(self,k,i):
        label = self.pdcode[k][i]
        return next((l,j) for (l,j) in self.arcs[label] if (l,j) != (k,i))

    def get_signs(self):
        """
        Not defined if there is an unlinked component
        """
        signs = {}
        for k, x in enumerate(self.pdcode):
            l,j = self.arc_complement(k,1)
            "l,j is the target crossing and index from the outgoing under of crossing k"
            while j%2 == 1 and l != k:
                l,j = self.arc_complement(l,(j+2)%4)

            if j % 2 == 1:
                self.split_detected = True
                return {}

            signs[k] = (-1)**(j//2)
        return signs

    def get_arc_root_edge(self):
        """
        Not defined if there is an unlinked component
        """
        if self.split_detected == True:
            return {}
        arc_root_edge = {}
        for k, e in enumerate(self.arcs):
            l,j = self.arcs[e][0]

            while j != 2:
                if self.signs[l] == 1:
                    if j == 1:
                        j = (j+2)%4
                    l,j = self.arc_complement(l,j)
                else: #if signs[l] == -1:
                    if j == 3:
                        j = (j+2)%4
                    l,j = self.arc_complement(l,j)

            arc_root_edge[e] = self.pdcode[l][j]
        return arc_root_edge

    def get_underarc_target_edge(self):
        """
        Not defined if there is an unlinked component
        """
        if self.split_detected == True:
            return {}
        arc_root_edge = {}
        for k, e in enumerate(self.arcs):
            l,j = self.arcs[e][0]

            while j != ((-self.signs[l])%4):
                if j == 0:
                    j = 2
                l,j = self.arc_complement(l,j)

            arc_root_edge[e] = self.pdcode[l][j]
        return arc_root_edge


    def get_components(self):
        remaining = set(self.arcs)
        components = []

        while remaining:
            label = next(iter(remaining))
            start = self.arcs[label][0]
            k, i = start
            component = []

            while True:
                label = self.pdcode[k][i]
                component += [label]
                remaining.remove(label)
                k, i = self.arc_complement(k, (i+2)%4)
                if (k,i) == start:
                    break
            components += [component]
        return components


    def reduced_mat_x(self):
        c = len(self.pdcode)
        z = symbols(f'x0:{c}')
        retained = sorted(set(self.arc_root_edge[i] for i in range(1,2*c+1)))
        idx = {label: i for i, label in enumerate(retained)}

        Ma = zeros(c,c)
        for j, cross in enumerate(self.pdcode):
            ro_in = idx[self.arc_root_edge[cross[1]]]
            ru_in = idx[self.arc_root_edge[cross[0]]]
            ru_out = idx[cross[2]]
            Ma[ru_out, ro_in] += 1-z[j]
            Ma[ru_out, ru_in] += z[j]
        return Ma, retained


    def reduced_mat_y(self):
        c = len(self.pdcode)
        z = symbols(f'y0:{c}')
        retained = sorted(set(self.underarc_target_edge[i] for i in range(1,2*c+1)))
        idx = {label: i for i, label in enumerate(retained)}

        Mb = zeros(c,c)
        for j, cross in enumerate(self.pdcode):
            ru_out = idx[self.underarc_target_edge[cross[2]]]
            if self.signs[j] == 1:
                ro_out = idx[self.underarc_target_edge[cross[1]]]
                ro_in = idx[cross[3]]
            else:
                ro_out = idx[self.underarc_target_edge[cross[3]]]
                ro_in = idx[cross[1]]
            Mb[ro_in, ru_out] += 1-z[j]
            Mb[ro_in, ro_out] += z[j]
        return Mb, retained


    def LG(self):
        if self.split_detected:
            return 0
        c = len(self.pdcode)
        Ma, rx = self.reduced_mat_x()
        Mb, ry = self.reduced_mat_y()
        hate = next(iter(set(rx) & set(ry)))
        ix = rx.index(hate)
        iy = ry.index(hate)
        Ma.col_del(ix)
        Ma.row_del(ix)
        Mb.col_del(iy)
        Mb.row_del(iy)
        if c <= 2:
            Pa = (eye(c-1)-Ma).to_DM().det()
            Pb = (eye(c-1)-Mb).to_DM().det()
        else:
            Pa = (eye(c-1)-Ma).to_DM().det().as_expr()
            Pb = (eye(c-1)-Mb).to_DM().det().as_expr()
        result = (-1)**(self.num_components-1)*expectation(Pa,Pb, c, self.signs)
        return result


def comp_LG(PD):
    start = perf_counter()
    L = PDLink(PD)
    poly = L.LG()
    elapsed = perf_counter() - start
    return poly,elapsed

if __name__ == "__main__":
    user_input = ast.literal_eval(input("Enter PD code: "))
    print(comp_LG(user_input))