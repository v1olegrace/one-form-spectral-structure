"""Read published formulas as data. Test one truncation mechanism by exact algebra."""
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from math import comb
from pathlib import Path
import ast
import json
import re
import tarfile
import sympy as sp

HERE = Path(__file__).resolve().parent
FILE = HERE.parent/"astra_audit_2026_12_12/reading/21_source.tar.gz"
URL = "https://arxiv.org/src/2312.16966v2"
DIGEST = "6024a277a0b70072a3c0a035c96edff1241ad7da4b7a75f18aaa8e09a8dbaa09"


def source():
    if not FILE.is_file():
        from urllib.request import urlopen
        with urlopen(URL,timeout=30) as response:
            body = response.read(2000000)
        if sha256(body).hexdigest()!=DIGEST:
            raise ValueError("Unexpected archive, check the publication version")
        FILE.parent.mkdir(exist_ok=True,parents=True)
        with FILE.open("xb") as stream:
            stream.write(body)
    if sha256(FILE.read_bytes()).hexdigest()!=DIGEST:
        raise ValueError("Unexpected local source")
    with tarfile.open(FILE) as archive:
        return tuple(archive.extractfile("anc/"+name+".wl").read().decode("utf8")
                     for name in ("twoloop_amp","twoloop_masterintegrals"))


def check_shuffle(data):
    # Compare all words of the two independent alphabets before using shuffle.
    start = data.index("fE24[{4}")
    block = data[start:data.index("fE25[",start)].split("->")[1].strip().rstrip(",")
    words = {}
    def symbol(match):
        name = "w" if match[2]=="w" else "z"
        word = tuple(int(i) for i in match[1].strip(",").split(","))
        key = name+"".join("a" if i<0 else "b" for i in word)
        words[key] = sp.Symbol(key)
        return key
    expression=re.sub(r"G\[((?:-?1,)+)([wz])\]",symbol,re.sub(r"\s+","",block))
    def parse(node):
        if isinstance(node,ast.Name):
            return words[node.id]
        if isinstance(node,ast.Constant) and type(node.value) is int:
            return sp.Integer(node.value)
        if isinstance(node,ast.UnaryOp) and isinstance(node.op,ast.USub):
            return -parse(node.operand)
        if isinstance(node,ast.BinOp):
            a,b=parse(node.left),parse(node.right)
            if isinstance(node.op,ast.Add):
                return a+b
            if isinstance(node.op,ast.Sub):
                return a-b
            if isinstance(node.op,ast.Mult):
                return a*b
        raise ValueError("Unexpected expression")
    observed = parse(ast.parse(expression,mode="eval").body)
    def signed_words(letter,n):
        if not n:
            return sp.Integer(1)
        return sum((-1)**w.count("b")*words[letter+"".join(w)] for w in product("ab",repeat=n))
    expected = 6*sum((-1)**k*signed_words("w",4-k)*signed_words("z",k) for k in range(5))
    assert sp.expand(observed-expected)==0
    return len(sp.Add.make_args(sp.expand(observed)))


def coefficient(n):
    # B(x)=(2 asin(sqrt(x)/2))^2. The fourth-power master is B^2/4.
    def b(j):
        return Q(2,j*j*comb(2*j,j))
    return sum(b(j)*b(n-j) for j in range(1,n))/4


def evaluate():
    amplitude,masters=source()
    count=check_shuffle(masters)
    compact=re.sub(r"\s+","",amplitude)
    part=compact.split("Mmmpp2LM[xs_")[1].split("Return[res]")[0]
    assert part.count("fE24[")==3
    assert "16/xs^2*fE24[{4},xs,xt,xu]" in part
    # Only the first argument survives the shuffle reduction on this branch.
    assert "r2L[{15},xs,xt,xu]*(fE24[{4},xu,xs,xt]" in part
    assert "r2L[{15},xs,xu,xt]*(fE24[{4},xt,xu,xs]" in part
    assert "r2L15[xi_,xj_,xk_]:=2+(4+4xj)/xi+4(xj^2+3xj-4)/xi^2" in compact
    s,p=sp.symbols("s p")
    powers=[2,-s]
    for j in range(2,8):
        powers.append(sp.expand(-s*powers[-1]-p*powers[-2]))
    def project(poly):
        polynomial=sp.Poly(sp.expand(s*poly),s,p)
        return sp.Matrix([polynomial.coeff_monomial(s**2*p**2),polynomial.coeff_monomial(p**3)])
    # Terms of degree <=3 in the symmetric powers cannot contribute to this pair.
    printed=project(Q(1090403,2881494000)*s*powers[4]+Q(475021,960498000)*powers[5]
                    +Q(475021,2881494000)*powers[6]/s)
    assert tuple(printed)==(Q(-16733,72037350),Q(-475021,1440747000))
    seventh=16*coefficient(7)*(s**7-powers[7])/s**2
    sixth=coefficient(6)*(4*s*powers[6]+12*p*powers[5])/s**2
    def show(v):
        return [str(c) for c in v]
    rows=[]
    for cutoff,term in ((6,seventh),(5,seventh+sixth)):
        lost=project(term)
        determinant=sp.Matrix.hstack(printed,lost).det()
        assert determinant!=0
        rows.append(dict(cutoff=cutoff,missing=show(lost),determinant=str(determinant)))
    return dict(status="Exact exclusion of two isolated uniform truncations in the f24 sector",
                archive=URL,sha256=DIGEST,word_products=count,
                sixth=str(coefficient(6)),seventh=str(coefficient(7)),
                printed_defect=show(printed),trials=rows)


if __name__=="__main__":
    result=evaluate()
    print(json.dumps(result,indent=1))
    (HERE/"helicity_check.json").write_text(json.dumps(result,indent=2))
