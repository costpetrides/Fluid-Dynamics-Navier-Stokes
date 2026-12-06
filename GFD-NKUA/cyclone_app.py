"""Run with streamlit run GFD-NKUA/cyclone_app.py."""
from dataclasses import asdict
import io
import json
import numpy as np
import matplotlib.pyplot as plt
import streamlit as st
from cyclone_cfd import Config, simulate

st.set_page_config(page_title="Cyclone CFD", layout="wide")
st.title("Axisymmetric cyclone CFD")
st.caption("Hydrostatic, constant-density boundary-layer model with prescribed pressure forcing.")

with st.sidebar.form("settings"):
    st.subheader("Physical parameters")
    f = st.number_input("Coriolis (s⁻¹)", min_value=1e-8, value=1e-4, format="%.8f")
    rho = st.number_input("Air density (kg/m³)", min_value=.01, value=1.2)
    Ah = st.number_input("Horizontal viscosity (m²/s)", min_value=0., value=10000.)
    Av = st.number_input("Vertical viscosity (m²/s)", min_value=.001, value=18.)
    pc = st.number_input("Central pressure (hPa)", min_value=1., value=1002.)
    pr = st.number_input("Outer pressure (hPa)", min_value=1., value=1012.)
    radius = st.number_input("Radius (km)", min_value=1., value=600.)
    height = st.number_input("Height (km)", min_value=.1, value=10.)
    core = st.number_input("Regularised core radius (km)", min_value=.1, value=100.)
    st.subheader("Initial and boundary conditions")
    initial = st.selectbox("Initial velocity", ["balanced", "rest"])
    ground = st.selectbox("Ground", ["no-slip", "free-slip"])
    nonlinear = st.checkbox("Include nonlinear advection and curvature", value=True)
    st.subheader("Numerical parameters")
    nr = st.number_input("Radial cells", min_value=8, max_value=240, value=80)
    nz = st.number_input("Vertical intervals", min_value=8, max_value=240, value=120)
    dt = st.number_input("Maximum time step (s)", min_value=.01, value=60.)
    hours = st.number_input("Duration (h)", min_value=.01, max_value=168., value=48.)
    run = st.form_submit_button("Run simulation")

if run:
    c = Config(radius=radius*1000, height=height*1000, core=core*1000,
               rho=rho, f=f, Ah=Ah, Av=Av, pc=pc*100, pr=pr*100,
               nr=int(nr), nz=int(nz), dt=dt, hours=hours,
               initial=initial, ground=ground, nonlinear=nonlinear)
    try:
        c.validate()
        with st.spinner("Solving momentum and continuity equations..."):
            result = simulate(c)
        st.session_state["result"] = result
    except (ValueError, RuntimeError, FloatingPointError) as exc:
        st.error(str(exc))

if "result" not in st.session_state:
    st.info("Set your experiment parameters and run the numerical solver.")
    st.stop()

res = st.session_state["result"]
st.caption("Displayed results correspond to the most recently completed run.")
cfg = res["config"]
a,b,c = st.columns(3)
a.metric("Final mean upper w", f"{100*res['mean_w'][-1]:.4f} cm/s")
b.metric("Ekman decay scale", f"{res['delta']:.1f} m")
c.metric("Max relative flux residual", f"{res['mass_residual'].max():.2e}")

times = res["t"]/3600
j = st.slider("Saved time index", 0, len(times)-1, len(times)-1)
st.write(f"Time: {times[j]:.3f} hours")
u,v,w = res["snapshots"][j]
fig,axes=plt.subplots(1,3,figsize=(14,4.5),layout="constrained")
for ax,q,title,unit in zip(axes,[u,v,100*w],["Radial velocity","Tangential velocity","Vertical velocity"],["m/s","m/s","cm/s"]):
    im=ax.pcolormesh(res["r"]/1000,res["z"]/1000,q.T,shading="auto",cmap="RdBu_r")
    fig.colorbar(im,ax=ax,label=unit)
    ax.set(title=title,xlabel="Radius (km)",ylabel="Height (km)")
st.pyplot(fig)
plt.close(fig)

fig,ax=plt.subplots(figsize=(8,3),layout="constrained")
ax.plot(times,100*res["mean_w"])
ax.set(xlabel="Time (h)",ylabel="Mean upper w (cm/s)")
ax.grid(alpha=.3)
st.pyplot(fig)
plt.close(fig)

buf=io.BytesIO()
np.savez_compressed(buf,**{k:v for k,v in res.items() if k!="config"})
st.download_button("Download numerical fields (NPZ)",buf.getvalue(),"cyclone_fields.npz")
st.download_button("Download configuration (JSON)",json.dumps(cfg,indent=2),"cyclone.json")
st.caption("The flux residual checks discrete volume closure. It does not alone validate the momentum model. See CYCLONE.md.")
