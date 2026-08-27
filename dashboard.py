from pathlib import Path

import pandas as pd
import plotly.express as px
import streamlit as st

from analysis import DB_PATH, connect, frequencies, responder_data, statistics, subset

st.set_page_config(page_title="Loblaw Bio Immune Trial", page_icon="🧬", layout="wide")
st.title("Loblaw Bio · Immune Cell Trial")
st.caption("Interactive analysis of cell composition, miraclib response, and early treatment subsets")
if not Path(DB_PATH).exists():
    st.error("Database not found. Run `make pipeline` first."); st.stop()

@st.cache_data
def data():
    with connect() as con:
        return frequencies(con), responder_data(con), subset(con)


def style_bar_chart(fig, x_title: str, y_title: str):
    """Apply consistent, high-visibility typography to dashboard bar charts."""
    fig.update_traces(
        texttemplate="<b>%{y:,.0f}</b>",
        textposition="inside",
        textfont=dict(size=18, color="white"),
        insidetextanchor="middle",
    )
    fig.update_layout(
        font=dict(size=15),
        xaxis_title=f"<b>{x_title}</b>",
        yaxis_title=f"<b>{y_title}</b>",
        legend_title_text="",
        uniformtext_minsize=16,
        uniformtext_mode="show",
    )
    fig.update_xaxes(tickfont=dict(size=15))
    fig.update_yaxes(tickfont=dict(size=14))
    return fig

freq, response, (baseline, summary) = data()
tab1, tab2, tab3 = st.tabs(["Frequency overview", "Responder analysis", "Baseline subset"])
with tab1:
    population = st.multiselect("Cell populations", sorted(freq.population.unique()), default=sorted(freq.population.unique()))
    view = freq[freq.population.isin(population)]
    st.dataframe(view, use_container_width=True, hide_index=True)
    st.download_button("Download frequency table", view.to_csv(index=False), "frequency_table.csv")
with tab2:
    box_filter1, box_filter2 = st.columns(2)
    selected_populations = box_filter1.multiselect(
        "Filter by cell population",
        sorted(response["population"].unique()),
        default=sorted(response["population"].unique()),
        key="boxplot_population_filter",
    )
    selected_response_groups = box_filter2.multiselect(
        "Show response groups",
        ["yes", "no"],
        default=["yes", "no"],
        format_func=lambda value: {
            "yes": "Responders",
            "no": "Non-responders",
        }[value],
        key="boxplot_response_filter",
    )
    statistical_data = response[
        response["population"].isin(selected_populations)
    ]
    boxplot_data = statistical_data[
        statistical_data["response"].isin(selected_response_groups)
    ]
    if boxplot_data.empty:
        st.warning("Select at least one population and response group to display the boxplot.")
    else:
        boxplot = px.box(
            boxplot_data,
            x="population",
            y="percentage",
            color="response",
            points="outliers",
            category_orders={"response": ["yes", "no"]},
            labels={
                "percentage": "Relative frequency (%)",
                "population": "Cell population",
                "response": "Response",
            },
            color_discrete_map={"yes": "#2A9D8F", "no": "#E76F51"},
        )
        boxplot.update_layout(
            font=dict(size=16),
            xaxis_title="<b>Cell population</b>",
            yaxis_title="<b>Relative frequency (%)</b>",
            legend_title_text="<b>Response</b>",
        )
        boxplot.update_xaxes(tickfont=dict(size=16))
        boxplot.update_yaxes(tickfont=dict(size=14))
        st.plotly_chart(boxplot, use_container_width=True)
    st.subheader("Mann–Whitney U tests with Benjamini–Hochberg FDR correction")
    st.caption(
        "Statistics compare responders with non-responders. FDR adjustment is "
        "always calculated across all five planned cell-population comparisons."
    )
    if statistical_data.empty:
        st.info("Select at least one population to display statistical results.")
    else:
        all_stats = statistics(response)
        stats = all_stats[
            all_stats["population"].isin(selected_populations)
        ].copy()
        st.dataframe(stats.style.format({"responders_median_pct": "{:.2f}", "nonresponders_median_pct": "{:.2f}",
                                          "median_difference_pp": "{:+.2f}", "p_value": "{:.3g}", "p_value_fdr_bh": "{:.3g}"}),
                     use_container_width=True, hide_index=True)
        nominal = stats.loc[
            stats.significant_unadjusted_0_05, "population"
        ].tolist()
        adjusted = stats.loc[stats.significant_fdr_0_05, "population"].tolist()
        st.info(
            "Nominally significant (unadjusted p < 0.05): "
            + (", ".join(nominal) if nominal else "none")
        )
        st.info(
            "Significant after FDR correction (adjusted p < 0.05): "
            + (", ".join(adjusted) if adjusted else "none")
        )
        nominal_only = stats[
            stats.significant_unadjusted_0_05 & ~stats.significant_fdr_0_05
        ]
        for row in nominal_only.itertuples(index=False):
            direction = "higher" if row.median_difference_pp > 0 else "lower"
            st.warning(
                f"{row.population} is significant at the unadjusted 0.05 level "
                f"(p = {row.p_value:.4f}; responder median is "
                f"{abs(row.median_difference_pp):.2f} percentage points "
                f"{direction}), but it does not remain significant after FDR "
                f"correction (adjusted p = {row.p_value_fdr_bh:.4f})."
            )
with tab3:
    st.subheader("Baseline melanoma PBMC samples treated with miraclib")
    st.caption(
        "Filters: indication = melanoma · sample type = PBMC · "
        "time from treatment start = 0 · treatment = miraclib"
    )

    unique_subjects = baseline.drop_duplicates(["project", "subject_id"])
    top1, top2 = st.columns(2)
    top1.metric("Qualifying samples", f"{len(baseline):,}")
    top2.metric("Unique subjects", f"{len(unique_subjects):,}")

    project_counts = pd.DataFrame(
        summary["sample_count_by_project"].items(), columns=["Project", "Samples"]
    )
    response_counts = pd.DataFrame(
        summary["unique_subjects_by_response"].items(),
        columns=["Response", "Subjects"],
    )
    gender_counts = pd.DataFrame(
        summary["unique_subjects_by_gender"].items(),
        columns=["Gender", "Subjects"],
    )
    response_counts["Response"] = response_counts["Response"].replace(
        {"yes": "Responders", "no": "Non-responders"}
    )
    gender_counts["Gender"] = gender_counts["Gender"].replace(
        {"M": "Male", "F": "Female"}
    )

    st.subheader("Requested counts")
    project_col, response_col, gender_col = st.columns(3)
    with project_col:
        st.markdown("#### Samples by project")
        for row in project_counts.itertuples(index=False):
            st.metric(str(row.Project), f"{row.Samples:,} samples")
    with response_col:
        st.markdown("#### Subjects by response")
        for row in response_counts.itertuples(index=False):
            st.metric(str(row.Response), f"{row.Subjects:,} subjects")
    with gender_col:
        st.markdown("#### Subjects by gender")
        for row in gender_counts.itertuples(index=False):
            st.metric(str(row.Gender), f"{row.Subjects:,} subjects")

    chart1, chart2, chart3 = st.columns(3)
    chart1.plotly_chart(
        style_bar_chart(
            px.bar(
                project_counts,
                x="Project",
                y="Samples",
                color="Project",
                color_discrete_sequence=px.colors.qualitative.Safe,
            ),
            "Project",
            "Samples",
        ),
        use_container_width=True,
    )
    chart2.plotly_chart(
        style_bar_chart(
            px.bar(
                response_counts,
                x="Response",
                y="Subjects",
                color="Response",
                color_discrete_map={
                    "Responders": "#2A9D8F",
                    "Non-responders": "#E76F51",
                },
            ),
            "Response",
            "Subjects",
        ),
        use_container_width=True,
    )
    chart3.plotly_chart(
        style_bar_chart(
            px.bar(
                gender_counts,
                x="Gender",
                y="Subjects",
                color="Gender",
                color_discrete_map={"Male": "#457B9D", "Female": "#C06C84"},
            ),
            "Gender",
            "Subjects",
        ),
        use_container_width=True,
    )

    st.subheader("All qualifying samples")
    filter1, filter2, filter3 = st.columns(3)
    selected_projects = filter1.multiselect(
        "Filter by project",
        sorted(baseline["project"].dropna().unique()),
        default=sorted(baseline["project"].dropna().unique()),
        key="baseline_project_filter",
    )
    selected_responses = filter2.multiselect(
        "Filter by response",
        sorted(baseline["response"].dropna().unique()),
        default=sorted(baseline["response"].dropna().unique()),
        format_func=lambda value: {
            "yes": "Responders",
            "no": "Non-responders",
        }.get(value, value),
        key="baseline_response_filter",
    )
    selected_genders = filter3.multiselect(
        "Filter by gender",
        sorted(baseline["gender"].dropna().unique()),
        default=sorted(baseline["gender"].dropna().unique()),
        format_func=lambda value: {"M": "Male", "F": "Female"}.get(
            value, value
        ),
        key="baseline_gender_filter",
    )
    filtered_baseline = baseline[
        baseline["project"].isin(selected_projects)
        & baseline["response"].isin(selected_responses)
        & baseline["gender"].isin(selected_genders)
    ]
    st.caption(
        f"Showing {len(filtered_baseline):,} of {len(baseline):,} qualifying samples"
    )
    st.dataframe(filtered_baseline, use_container_width=True, hide_index=True)
    st.download_button(
        "Download filtered baseline samples",
        filtered_baseline.to_csv(index=False),
        "filtered_baseline_melanoma_pbmc_miraclib.csv",
    )
