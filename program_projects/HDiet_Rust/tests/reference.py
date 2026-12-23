"""Optional fixture generator. Run with python tests/reference.py /path/to/hdiet_gui.py"""
import sys, runpy, json, math, random
from pathlib import Path
p=runpy.run_path(sys.argv[1])
ns,ages=p["NUCLIDES"],p["AGES"]
rng=random.Random(724)
cases=[]
for a,age in enumerate(ages):
    for i in range(20):
        cfg=dict(p["DEFAULT_PARAMS"])
        tr=dict(p["DEFAULT_TRAD"])
        overrides={}
        if i>=10:
            cfg.update(D_ref=3e-4,M=410.,M_infant=125.,T=55.,r=0.052)
            tr.update(K_ex=4600.,raeq_K=0.09)
            overrides[ns[i%8],age]=1.077e-6
        params=p["params_for_age"](age,cfg)
        foods=[]
        items=[]
        for b in range(2):
            act={n:rng.random()*120 for n in ns if i%2==0 or rng.random()>0.35}
            if i==0 and b==0:act={n:v[0] for n,v in p["EXAMPLE"]["activities"].items()}
            if i==1:act={n:0. for n in ns}
            if i==2:act={"Ra-228":0.,"Th-232":31.}
            if i==3:act={"Cs-137":5.}
            unc={n:x/25 for n,x in act.items()}
            if i==0 and b==0:unc={n:v[1] for n,v in p["EXAMPLE"]["activities"].items()}
            k=180. if i%3==0 else None
            m=0.05 if b==0 else 15.
            portion=20. if i%3!=1 else 0.
            fc=[0.1,1.,0.052][i%3]
            sc=p["scenario_list"](params,m,portion,fc)
            r=p["compute"](act,unc,age,params,tr,p["COEFF_PRESET"],overrides,sc,k)
            for t in r['crit']:
                if not math.isfinite(t['g_d']):t['g_d']=None
            foods.append(dict(input=dict(name="test",basis=0,act=[act.get(n) for n in ns],unc=[unc.get(n,0.) for n in ns],k=k,m=m,portion=portion,custom=fc),result=r))
            items.append(dict(activities=act,unc=unc,m=m))
        rows,total=p['basket_summary'](items,age,params,tr,p['COEFF_PRESET'],overrides)
        cases.append(dict(age=a,config=dict(params=cfg,trad=tr,overrides={'|'.join(k):v for k,v in overrides.items()}),foods=foods,total=total,rows=rows))
Path(__file__).with_name('reference.json').write_text(json.dumps(cases,allow_nan=False,separators=(',',':')),encoding='utf8')
