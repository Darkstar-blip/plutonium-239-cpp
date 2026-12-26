import numpy as np
import pandas as pd
import plotly.graph_objects as go


def build_all_orbitals_html(
    csv_path: str = "pu239_all_orbitals.csv",
    output_html: str = "pu239_all_orbitals.html",
):
    df = pd.read_csv(csv_path)
    subshells = list(dict.fromkeys(df["subshell"]))

    traces = []
    for sub in subshells:
        sub_df = df[df["subshell"] == sub]
        e_count = int(sub_df["electrons"].iloc[0])
        z_eff = float(sub_df["z_eff"].iloc[0])
        traces.append(
            go.Scatter3d(
                x=sub_df["x"],
                y=sub_df["y"],
                z=sub_df["z"],
                mode="markers",
                name=f"{sub} ({e_count}e⁻, Z_eff≈{z_eff:.1f})",
                marker=dict(
                    size=2.0,
                    color=np.log10(sub_df["density"] + 1e-12),
                    colorscale="Plasma",
                    opacity=0.6,
                ),
                visible=True,
            )
        )

    fig = go.Figure(data=traces)

    # Dropdown buttons: All orbitals + each individual subshell
    buttons = [
        dict(
            label="All Orbitals (17 Subshells)",
            method="update",
            args=[
                {"visible": [True] * len(subshells)},
                {"title": "Plutonium-239 (²³⁹Pu) — All 17 Electronic Subshells ([Rn] 5f⁶ 7s²)"},
            ],
        )
    ]
    for idx, sub in enumerate(subshells):
        vis = [i == idx for i in range(len(subshells))]
        e_count = int(df[df["subshell"] == sub]["electrons"].iloc[0])
        buttons.append(
            dict(
                label=f"{sub} ({e_count}e⁻)",
                method="update",
                args=[
                    {"visible": vis},
                    {"title": f"Plutonium-239 (²³⁹Pu) — {sub} Subshell ({e_count} electrons)"},
                ],
            )
        )

    fig.update_layout(
        title="Plutonium-239 (²³⁹Pu) — All 17 Electronic Subshells ([Rn] 5f⁶ 7s²)",
        template="plotly_dark",
        updatemenus=[
            dict(
                active=0,
                buttons=buttons,
                x=0.01,
                xanchor="left",
                y=0.99,
                yanchor="top",
                bgcolor="#1f2937",
                font=dict(color="white"),
            )
        ],
        scene=dict(
            xaxis=dict(visible=False),
            yaxis=dict(visible=False),
            zaxis=dict(visible=False),
            aspectmode="data",
        ),
        margin=dict(l=0, r=0, b=0, t=50),
    )

    fig.write_html(output_html)
    print(f"Saved interactive viewer to {output_html}")


if __name__ == "__main__":
    build_all_orbitals_html()
