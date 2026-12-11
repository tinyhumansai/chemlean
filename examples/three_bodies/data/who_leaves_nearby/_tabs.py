import csv, collections, subprocess, io
from fractions import Fraction
rows=list(csv.DictReader(open("data/who_leaves_nearby.csv")))
still=[int(r["number"]) for r in csv.DictReader(open("data/any_start_longer.csv")) if r["answer"] in("late","waiting")]
needs={int(r["number"]):r for r in csv.DictReader(open("data/what_staying_needs.csv"))}
kam=subprocess.run(["git","show","three-body-kam-195:examples/three_bodies/data/kam_for_the_195.csv"],capture_output=True,text=True).stdout
kam={int(r["number"]):r for r in csv.DictReader(io.StringIO(kam))}
least={}
for r in rows:
    if r["answer"] in("hit","leaves"):
        n=int(r["number"]);d=Fraction(r["delta"]); least[n]=min(d,least.get(n,d))
print("rows",len(rows),collections.Counter(r["answer"] for r in rows))
print("least",collections.Counter(str(v) for v in least.values()),len(least))
for name,f in (("needs",lambda n:needs[n]["what is left"]),("dirs",lambda n:needs[n]["directions"]),("class",lambda n:kam[n]["class"])):
    c=collections.Counter((f(n), n in least) for n in still)
    print(name, sorted(c.items()))
g=list(csv.DictReader(open("data/who_leaves_nearby/guesses.csv")))
for d in ("1/1000","1/1000000","1/1000000000"):
    c=collections.Counter(r["guess"] for r in g if r["delta"]==d and r["k"]!="0"); print("600s",d,dict(c))
g2=list(csv.DictReader(open("data/who_leaves_nearby/guesses_longer.csv")))
for d in ("1/1000","1/1000000","1/1000000000"):
    c=collections.Counter(r["guess"] for r in g2 if r["delta"]==d and r["k"]!="0"); print("2400s",d,dict(c))
end1={int(r["number"]) for r in g if r["k"]!="0" and r["guess"] in("hit","leaves")}
end2={int(r["number"]) for r in g2 if r["k"]!="0" and r["guess"] in("hit","leaves")}
slow={int(r["number"]) for r in g+g2 if r["guess"]=="slow"}
calm=sorted(set(still)-end1-end2)
print("guessed end 600:",len(end1),"2400:",len(end2),"neither:",len(calm), "of which slow:",sorted(set(calm)&slow))
print("calm not slow:", sorted(set(calm)-slow))
print("calm class:", collections.Counter(kam[n]["class"] for n in calm), collections.Counter(needs[n]["what is left"] for n in calm))
print("times:", sorted(float(r["sure at (s)"]) for r in rows if r["answer"]in("hit","leaves"))[-5:], max(int(r["bits"]) for r in rows if r["bits"]), sum(int(r["seconds"]) for r in rows))
