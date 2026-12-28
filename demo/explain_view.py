import altair as alt
import pandas as pd
import streamlit as st
from molqm import explain

def bars(frame,axis,waterfall=False):
    d=frame.copy()
    d['start']=d.end-d.change
    d['sign']=d.change.map(lambda v:'Increase' if v>=0 else 'Decrease')
    if waterfall:
        d.loc[d.index[-1],'sign']='Remainder'
    order=d.descriptor.tolist()
    base=alt.Chart(d).encode(y=alt.Y('descriptor:N',sort=order,title=None,axis=alt.Axis(labelLimit=320)),
        tooltip=['descriptor',alt.Tooltip('change:Q',format='+.5f',title=axis)])
    chart=base.mark_bar(size=17,cornerRadius=2).encode(
        x=alt.X('start:Q',title=axis,scale=alt.Scale(zero=not waterfall)),x2='end:Q',
        color=alt.Color('sign:N',scale=alt.Scale(domain=['Increase','Decrease','Remainder'],range=['#159b8c','#df6449','#75859c']),legend=None))
    if waterfall:
        lines=pd.DataFrame({'x':[d.start.iloc[0],d.end.iloc[-1]],'label':['Baseline','SHAP sum']})
        chart=chart+alt.Chart(lines).mark_rule(strokeDash=[4,3],color='#889bad').encode(x='x:Q',tooltip=['label','x'])
    st.altair_chart(chart.properties(height=32*len(d)),width='stretch')

def render(df,i,props,examples):
    labels={k:v for k,v,u in props}
    a,b=st.columns([2,3])
    t=a.selectbox("Explain property",list(labels),format_func=labels.get)
    n=b.slider("Descriptors to show",5,20,10)
    unit=dict((k,u) for k,v,u in props)[t]
    s=df.loc[i,'smiles']
    st.caption(f"Selected molecule · {s}")
    key=(s,t)
    if st.session_state.get('local_key')!=key:
        with st.spinner('Computing TreeSHAP contributions…'):
            st.session_state.local_values=explain(s,t)
            st.session_state.local_key=key
    e=st.session_state.local_values
    v=e.iloc[0]
    if abs(v.prediction-df.loc[i,t])>1e-4:
        st.error('Prediction mismatch. Reload the model before interpreting.')
        return
    x,y,z=st.columns(3)
    x.metric("Model baseline",f"{v.baseline:.4f} {unit}",border=True)
    y.metric("Net contribution",f"{e.shap.sum():+.4f} {unit}",border=True)
    z.metric(labels[t],f"{v.prediction:.4f} {unit}",border=True)
    ranked=e.iloc[e.shap.abs().argsort()[::-1]].reset_index(drop=True)
    d=ranked.head(n)[['descriptor','shap']].rename(columns={'shap':'change'}).copy()
    view=st.radio('Contribution view',['Waterfall','Signed contributions'],horizontal=True)
    st.caption('Teal raises the estimate. Orange lowers it. Hover over a bar for the exact contribution.')
    if view=='Waterfall':
        d.loc[n]=[f'Other {len(e)-n:,} descriptors',ranked.shap.iloc[n:].sum()]
        d['end']=v.baseline+d.change.cumsum()
        bars(d,f'{labels[t]} ({unit})',True)
        st.caption(f"Grey combines the remaining contributions. Dashed lines show the baseline and final sum. Absolute rounding difference {abs(v.rounding_error):.2g} {unit}.")
    else:
        d['end']=d.change
        bars(d,f'SHAP contribution ({unit})')
    with st.expander('Descriptor values and interpretation'):
        st.write('Atom mean averages a feature over all atoms. C, N and O means restrict it to that element. Membership indicates atoms in matching functional groups. SD measures variation across atoms. Missing subsets are represented by zero.')
        st.write('Morgan bits encode hashed neighborhoods at the stated bond radius. Several patterns may share a bit. A zero feature can still affect a prediction. Attributions describe model behavior and cannot establish causality.')
        st.dataframe(ranked[['feature_id','descriptor','value','shap']],hide_index=True)
    st.download_button('Download all contributions',ranked.to_csv(index=False),f'{t}_shap.csv','text/csv',icon=':material/download:')
    st.subheader('Global feature importance')
    cohort=tuple(df.smiles) if len(df)>1 else tuple(examples.values())
    source='valid batch rows' if len(df)>1 else 'built-in examples'
    st.caption(f'Mean absolute contribution across {len(cohort)} {source}. This describes this selection only. Repeated rows count separately.')
    if st.button('Calculate global importance',icon=':material/bar_chart:'):
        total=None
        progress=st.progress(0)
        for j in range(0,len(cohort),8):
            block=explain(cohort[j:j+8],t)
            partial=block.shap.abs().groupby(block.descriptor).sum()
            total=partial if total is None else total+partial
            progress.progress(min(1,(j+8)/len(cohort)))
        progress.empty()
        st.session_state.global_shap=((cohort,t),(total/len(cohort)).sort_values(ascending=False).rename('mean_abs_shap').reset_index())
    if st.session_state.get('global_shap',(None,))[0]==(cohort,t):
        scores=st.session_state.global_shap[1]
        st.altair_chart(alt.Chart(scores.head(n)).mark_bar(color='#159b8c').encode(
            y=alt.Y('descriptor:N',sort='-x',title=None,axis=alt.Axis(labelLimit=320)),
            x=alt.X('mean_abs_shap:Q',title=f'Mean absolute SHAP ({unit})'),tooltip=['descriptor','mean_abs_shap']),width='stretch')
        st.download_button('Download global importance',scores.to_csv(index=False),f'{t}_importance.csv','text/csv')
