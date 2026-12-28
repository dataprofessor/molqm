from pathlib import Path
import streamlit as st
import pandas as pd
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
from rdkit.Chem.Draw import rdMolDraw2D
from base64 import b64encode
from molqm import assess
from molqm.domain import validate

st.set_page_config(page_title="molqm · Molecular properties",page_icon=":material/science:",layout="wide")
examples={"Aspirin":"CC(=O)Oc1ccccc1C(=O)O","Ethanol":"CCO","Caffeine":"Cn1c(=O)c2c(ncn2C)n(C)c1=O","Phosphoric acid":"OP(=O)(O)O"}
props=[('homo_ev','HOMO','eV'),('lumo_ev','LUMO','eV'),('gap_ev','Energy gap','eV'),('rel_energy_ev','Relative energy','eV'),('dipole_debye','Dipole moment','D'),('min_mulliken','Minimum charge','e'),('max_mulliken','Maximum charge','e')]
st.title(":material/science: molqm")
st.caption("Quantum chemical properties from SMILES  ·  PubChemQC  ·  Local research preview")
with st.sidebar:
    markup,script=Path(__file__).with_name("theme.html").read_text().split("<script>")
    st.components.v2.component("molqm_mode",html=markup,js=script.split("</script>")[0],isolate_styles=False)(key="appearance")
    st.subheader(":material/tune: Prediction settings")
    mode=st.radio("Input",["Single molecule","Batch"])
    level=st.segmented_control("Prediction interval",[80,90,95],default=90,format_func=lambda n:f"{n}%",required=True)
    adaptive=st.toggle("Adaptive intervals",help="Experimental widths vary by molecule. Default widths depend on the calibration group.")
    strict=st.checkbox("Reject flagged inputs",help="Skip salts, charged molecules, radicals, phosphorus and molecules with 53 or more heavy atoms.")
    st.divider()
    st.markdown("**7 property models**  \n950,000 fitting molecules  \n50,000 validation molecules")
    st.caption("Intervals describe coverage across comparable molecules. Temporal and unfamiliar chemistry can reduce coverage.")
if mode=="Single molecule":
    def choose():
        st.session_state.entry=examples[st.session_state.example]
    left,right=st.columns([1,3])
    left.selectbox("Load example",list(examples),key="example",on_change=choose)
    st.session_state.setdefault("entry",examples["Aspirin"])
    s=right.text_input("SMILES",key="entry").strip()
    items=[s]
else:
    file=st.file_uploader("Upload a CSV with a smiles column",type="csv")
    if file:
        try:
            data=pd.read_csv(file,dtype=str,keep_default_na=False)
            data.columns=data.columns.str.strip().str.lower()
            items=data['smiles'].str.strip().tolist()
        except Exception:
            st.error("Check the CSV format and include a single smiles column.")
            st.stop()
    else:
        items=[s.strip() for s in st.text_area("One SMILES per line","CCO\nCC(=O)O\nc1ccccc1").splitlines() if s.strip()]
    if not items: st.stop()
    if not st.button(f"Predict {len(items)} molecules",type="primary",icon=":material/play_arrow:") and st.session_state.get("ran")!=(items,level,adaptive,strict):
        st.stop()
    st.session_state.ran=(items,level,adaptive,strict)

def run():
    valid=[]
    errors={}
    for i,s in enumerate(items):
        try:
            _,issues=validate(s,i+1)
            if strict and issues: raise ValueError(', '.join(issues))
            valid.append(i)
        except ValueError as e: errors[i]=str(e)
    blocks=[]
    bar=st.progress(0) if len(items)>1 else None
    def score(ix):
        try:
            block=assess([items[i] for i in ix],interval=level,adaptive=adaptive)
            block.index=ix
            blocks.append(block)
        except ValueError as e:
            if len(ix)==1: errors[ix[0]]=str(e)
            else:
                for i in ix: score([i])
    for k in range(0,len(valid),32):
        score(valid[k:k+32])
        if bar: bar.progress(min(1,(k+32)/len(valid)))
    if bar: bar.empty()
    df=pd.concat(blocks).sort_index() if blocks else pd.DataFrame()
    return df,errors

key=(items,level,adaptive,strict)
if st.session_state.get("key_last")!=key:
    with st.spinner("Calculating descriptors and checking the fitting set…"):
        st.session_state.output=run()
        st.session_state.key_last=key
df,errors=st.session_state.output
if errors:
    st.warning(f"{len(errors)} input(s) skipped. First issue — {next(iter(errors.values()))}")
out=df.reindex(range(len(items))).copy()
out['smiles']=items
out['error']=[errors.get(i,'') for i in range(len(items))]
out['row']=range(1,len(items)+1)
out['interval_method']='adaptive' if adaptive else 'group'
out['interval_percent']=level
if mode=="Batch":
    st.dataframe(out[['row','smiles','error']+[k for k,_,_ in props if k in out]],hide_index=True)
    st.download_button("Download all rows",out.to_csv(index=False),"molqm_batch.csv","text/csv",icon=":material/download:")
if df.empty: st.stop()
i=st.selectbox("Inspect molecule",df.index.tolist(),format_func=lambda j:f"{j+1} · {items[j]}") if mode=="Batch" else 0
r=df.loc[i]
if r.input_warnings: st.warning(r.input_warnings)
overview,why=st.tabs([":material/science: Predictions",":material/psychology: Explain"],on_change="rerun",key="analysis_tab")
with overview:
    mol=Chem.MolFromSmiles(items[i])
    a,b=st.columns([2,3],border=True)
    with a:
        st.subheader("Structure")
        drawings=[]
        for theme in ("light","dark"):
            drawer=rdMolDraw2D.MolDraw2DCairo(960,525)
            opts=drawer.drawOptions()
            if theme=="dark":
                rdMolDraw2D.SetDarkMode(opts)
                opts.updateAtomPalette({6:(.89,.94,.97),7:(.45,.73,1.),8:(1.,.46,.46),9:(.45,.92,.71),17:(.42,.88,.54),35:(1.,.62,.43)})
            opts.clearBackground=False
            opts.bondLineWidth=3
            drawer.DrawMolecule(mol)
            drawer.FinishDrawing()
            png=b64encode(drawer.GetDrawingText()).decode()
            drawings.append(f'<img class="mol-{theme}" alt="Molecular structure" style="width:100%" src="data:image/png;base64,{png}">')
        st.html("""<style>
        .mol-dark {display:none}
        body:has(#molqm-mode[aria-checked="true"]) .mol-light {display:none}
        body:has(#molqm-mode[aria-checked="true"]) .mol-dark {display:block}
        </style>"""+"".join(drawings))
        st.markdown(f"**{rdMolDescriptors.CalcMolFormula(mol)}**  ·  {mol.GetNumHeavyAtoms()} heavy atoms")
        st.caption(f"Calibration group · {r.interval_group}")
    with b:
        st.subheader(f"Predictions · {level}% intervals")
        table=pd.DataFrame([[label,unit,r[k],r[f'{k}_lo{level}'],r[f'{k}_hi{level}']] for k,label,unit in props],columns=['Property','Unit','Estimate','Lower','Upper'])
        st.dataframe(table,hide_index=True,height=284,column_config={k:st.column_config.NumberColumn(format="%.4f") for k in ['Estimate','Lower','Upper']})
        st.caption("Charges are Mulliken extrema. Relative energy uses atomic reference energies.")
        if mode=="Single molecule": st.download_button("Download results",out.to_csv(index=False),"molqm.csv","text/csv",icon=":material/download:")
    st.subheader(":material/fact_check: Reliability")
    x,y,z=st.columns(3,border=True)
    x.metric("Nearest Tanimoto",f"{r.nearest_tanimoto:.3f}")
    x.caption(f"Training CID {int(r.nearest_fit_cid)} · ECFP4")
    y.metric("Outside fitting range",f"{int(r.outside_fit_range_count)} / 5,242")
    y.caption("Raw molecular descriptors")
    z.metric("Gap discrepancy",f"{r.gap_discrepancy_ev:.3f} eV")
    z.caption(f"LUMO − HOMO = {r.orbital_gap_ev:.3f} eV")
    flags=[label for k,label in [('low_similarity','Low structural similarity'),('outside_fit_range_count','Descriptor extrapolation'),('unusual_gap_discrepancy','Unusual gap discrepancy'),('negative_gap','Negative gap'),('orbital_inversion','Inverted orbitals'),('negative_dipole','Negative dipole magnitude'),('reversed_charge_extrema','Reversed charge extrema')] if r[k]]
    if flags: st.warning(" · ".join(flags))
    st.caption("Similarity and descriptor ranges help identify unfamiliar chemistry. Passing these checks cannot guarantee accuracy.")
    with st.expander("How to interpret these results"):
        st.write("Seven XGBoost models estimate properties independently. The energy gap can differ from LUMO minus HOMO. Differences above 0.436 eV trigger a warning.")
        st.write("The nearest match uses 1,024-bit Morgan fingerprints. Low similarity means below the calibration group’s 10th percentile. A fingerprint match does not prove structural identity.")
        st.write("Group intervals use 1,200 calibration molecules per group. Adaptive intervals use 400 to estimate error scale and 800 to calibrate widths. Each interval applies to one property. On the temporal split, nominal 90% group intervals covered 86.9% of predictions on average.")

if why.open:
    with why:
        from explain_view import render
        render(df,i,props,examples)
