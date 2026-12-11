import csv, collections, subprocess, io, sys
from fractions import Fraction
rows=list(csv.DictReader(open("data/who_leaves_nearby.csv")))
still=[int(r["number"]) for r in csv.DictReader(open("data/any_start_longer.csv")) if r["answer"] in("late","waiting")]
kam=subprocess.run(["git","show","three-body-kam-195:examples/three_bodies/data/kam_for_the_195.csv"],capture_output=True,text=True).stdout
kam={int(r["number"]):r for r in csv.DictReader(io.StringIO(kam))}
def least(kinds):
    out={}
    for r in rows:
        if r["answer"] in kinds:
            n=int(r["number"]);d=Fraction(r["delta"]); out[n]=min(d,out.get(n,d))
    return out
la,ll=least(("hit","leaves")),least(("leaves",))
nine=Fraction(1,10**9)
ok=[r for r in rows if r["answer"] in("hit","leaves")]
g=list(csv.DictReader(open("data/who_leaves_nearby/guesses.csv")))+list(csv.DictReader(open("data/who_leaves_nearby/guesses_longer.csv")))
ended={int(r["number"]) for r in g if r["k"]!="0" and r["guess"] in("hit","leaves")}
calm=sorted(set(still)-ended)
them=list(csv.DictReader(open("data/who_leaves_nearby/themselves.csv")))
selfs=[r for r in them if r["answer"] in("hit","leaves")]
none=[n for n in still if n not in la]
cross=collections.Counter((kam[n]["class"], n in la) for n in still)
v={
 "N_ANY":len(la),"N_9":sum(d==nine for d in la.values()),"L_ANY":len(ll),"L_9":sum(d==nine for d in ll.values()),
 "N_SELF":len(selfs),"SELF_LIST":", ".join(f"{r['number']} ({'two hit' if r['answer']=='hit' else 'one leaves'})" for r in selfs),
 "STILL_OPEN":94-len(selfs),"N_NONE":len(none),"N_CALM":len(calm),
 "CALM_NESTED":sum(kam[n]["class"]=="nested" for n in calm),
 "WRONG_KIND":sum(r["guess"]!=r["answer"] for r in ok),"N_PROVED":len(ok),
 "HOURS":round(sum(int(r["seconds"]) for r in rows)/3600),
 "N_RUNS":len(rows),"N_LEAVES":sum(r["answer"]=="leaves" for r in rows),"N_HIT":sum(r["answer"]=="hit" for r in rows),"N_LATE":sum(r["answer"]=="late" for r in rows),
 "T_MAX":max(float(r["sure at (s)"]) for r in ok),"BITS_MAX":max(int(r["bits"]) for r in ok),
 "N_SELF_TRIED":len(them),
 "CROSS":"; ".join(f"{k[0]}: {cross[(k[0],True)]} with a proved neighbour, {cross[(k[0],False)]} without" for k in sorted({(c,) for c,_ in cross})),
 "SELF_TABLE":"\n".join(f"{r['number']:>5}  guessed {r['guess']:6}  proved {r['answer']:6}  {('who ' + r['who']) if r['who'] else '':8}  sure at {r['sure at (s)'] or '-':>8} s  {r['steps'] or '-':>6} steps  {r['bits'] or '-':>4} bits  {r['seconds']:>5} s on the clock" for r in them),
}
for k,x in v.items(): print(k,"=",x)
print("calm:",calm)
print("nested with proved:", sorted(n for n in still if kam[n]["class"]=="nested" and n in la))
import json; json.dump({k:str(x) for k,x in v.items()}, open("data/who_leaves_nearby/_fill.json","w"))
