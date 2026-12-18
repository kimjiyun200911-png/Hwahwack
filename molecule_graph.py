"""분자 그래프(정점=원자, 간선=결합)로 수소 결합 가능 여부와 끓는점 순서를 예측하는 예제"""

MASS = {"H": 1, "C": 12, "N": 14, "O": 16, "F": 19}      # 원자량
VALENCE = {"H": 1, "C": 4, "N": 3, "O": 2, "F": 1}        # 결합 수(옥텟 규칙 기준)
HB_ATOMS = {"N", "O", "F"}                                 # 수소 결합에 관여하는 원자


def build(atoms, bonds):
    """atoms: {번호: 원소}, bonds: [(번호, 번호), ...] -> 인접 리스트 그래프"""
    g = {i: {"el": e, "nbr": []} for i, e in atoms.items()}
    for a, b in bonds:
        g[a]["nbr"].append(b)
        g[b]["nbr"].append(a)
    return g


def add_hydrogens(g):
    """각 원자의 결합 수가 VALENCE가 되도록 H를 자동으로 붙임"""
    nxt = max(g) + 1
    for i in list(g):
        need = VALENCE[g[i]["el"]] - len(g[i]["nbr"])
        for _ in range(need):
            g[nxt] = {"el": "H", "nbr": [i]}
            g[i]["nbr"].append(nxt)
            nxt += 1
    return g


def check_valence(g):
    """모든 원자가 결합 수 규칙을 만족하는지 검사"""
    return all(len(v["nbr"]) == VALENCE[v["el"]] for v in g.values())


def formula(g):
    count = {}
    for v in g.values():
        count[v["el"]] = count.get(v["el"], 0) + 1
    return "".join(f"{e}{count[e]}" for e in ("C", "H", "N", "O", "F") if e in count)


def molar_mass(g):
    return sum(MASS[v["el"]] for v in g.values())


def has_hbond_donor(g):
    """N, O, F에 직접 결합한 H가 있으면 수소 결합 가능 (부분구조 검색)"""
    return any(v["el"] == "H" and g[v["nbr"][0]]["el"] in HB_ATOMS
               for v in g.values())


def branching(g):
    """탄소 이웃 탄소가 3개 이상인 탄소의 수 (가지가 많을수록 분산력 약함)"""
    return sum(1 for v in g.values() if v["el"] == "C"
               and sum(g[n]["el"] == "C" for n in v["nbr"]) >= 3)


def score(g):
    """클수록 끓는점이 높다고 예측: (수소 결합, 분자량, -가지 수)"""
    return (has_hbond_donor(g), molar_mass(g), -branching(g))


def molecule(atoms, bonds):
    return add_hydrogens(build(atoms, bonds))


# 분자 정의 (H는 자동으로 채워짐)
data = {
    "에탄올":        (molecule({1: "C", 2: "C", 3: "O"}, [(1, 2), (2, 3)]), 78.4),
    "다이메틸 에터": (molecule({1: "C", 2: "O", 3: "C"}, [(1, 2), (2, 3)]), -24.8),
    "뷰테인":        (molecule({1: "C", 2: "C", 3: "C", 4: "C"}, [(1, 2), (2, 3), (3, 4)]), -0.5),
    "아이소뷰테인":  (molecule({1: "C", 2: "C", 3: "C", 4: "C"}, [(1, 2), (2, 3), (2, 4)]), -11.7),
}

print("[분자 정보]")
for name, (g, bp) in data.items():
    print(f"{name:8s} {formula(g):10s} 결합 수 규칙: {check_valence(g)}  "
          f"수소 결합: {has_hbond_donor(g)}  실제 끓는점: {bp}°C")

order = sorted(data, key=lambda n: score(data[n][0]), reverse=True)
real = sorted(data, key=lambda n: data[n][1], reverse=True)
print("\n예측 순서(높음→낮음):", " > ".join(order))
print("실제 순서(높음→낮음):", " > ".join(real))
print("예측 일치:", order == real)
