import pandas as pd


# Arguments:
# df_list          ... list of pandas DataFrames (binary matrices of disorders)
# present_symptoms ... list of present symptoms (strings)
# absent_symptoms  ... list of absent symptoms (strings)
# mode             ... "open_world" (out-of-domain = NaN) or "closed_world" (fillna(0))
# coverage_policy  ... "all" (explain all present), "any" (explain >= 1), or "none"
def recommend_next_symptoms(df_list, present_symptoms=None, absent_symptoms=None, mode="open_world", coverage_policy="all"):
    present_symptoms = list(dict.fromkeys(present_symptoms or []))
    absent_symptoms = list(dict.fromkeys(absent_symptoms or []))

    if set(present_symptoms) & set(absent_symptoms):
        raise ValueError("A symptom cannot be both present and absent.")

    df_filtered = pd.concat(df_list, ignore_index=True)

    # old mode, no comorbidity
    if mode == "closed_world":
        df_filtered = df_filtered.fillna(0)

    # Step 1: Filter by present (== 1) and absent (== 0) symptoms
    # In open_world mode, NaN (irrelevant / out-of-domain) is never excluded
    for s in present_symptoms:
        if s in df_filtered.columns:
            if mode == "open_world":
                df_filtered = df_filtered[(df_filtered[s] == 1) | df_filtered[s].isna()]
            else:
                df_filtered = df_filtered[df_filtered[s] == 1]
        elif mode == "closed_world":
            df_filtered = df_filtered.iloc[0:0]

    for s in absent_symptoms:
        if s in df_filtered.columns:
            if mode == "open_world":
                df_filtered = df_filtered[(df_filtered[s] == 0) | df_filtered[s].isna()]
            else:
                df_filtered = df_filtered[df_filtered[s] == 0]

    # Step 1b: Coverage filter (how many present symptoms each disorder explains)
    if present_symptoms and coverage_policy != "none" and not df_filtered.empty:
        keep_disorders = []
        for disorder, group in df_filtered.groupby("disorder"):
            explained = sum(1 for s in present_symptoms if s in group.columns and group[s].notna().all())

            if (coverage_policy == "all" and explained == len(present_symptoms)) or (coverage_policy == "any" and explained > 0):
                keep_disorders.append(disorder)

        df_filtered = df_filtered[df_filtered["disorder"].isin(keep_disorders)]

    # Remove already recorded symptoms
    clean_symptoms = [s for s in (present_symptoms + absent_symptoms) if s in df_filtered.columns]
    if clean_symptoms:
        df_filtered = df_filtered.drop(columns=clean_symptoms)

    possible_disorders = sorted(df_filtered["disorder"].unique().tolist())

    # Output 1: Possible Disorders
    print("Possible disorders:", ", ".join(possible_disorders) if possible_disorders else "(none)")
    print()

    if len(possible_disorders) < 2:
        return

    # Step 2: Mean aggregation (NaN stays NaN for irrelevant symptoms)
    symptom_cols = [c for c in df_filtered.columns if c != "disorder"]
    df_grouped = df_filtered.groupby("disorder", as_index=False)[symptom_cols].mean()

    ones_by_row = df_grouped[symptom_cols].apply(lambda r: r[r == 1].index.tolist(), axis=1)
    zeros_by_row = df_grouped[symptom_cols].apply(lambda r: r[r == 0].index.tolist(), axis=1)

    diff1 = set(sum(ones_by_row.tolist(), []))
    diff0 = set(sum(zeros_by_row.tolist(), []))

    # Ignore symptoms that are 1 (or 0) in ALL remaining disorders
    n_dis = len(possible_disorders)
    diff1 = {s for s in diff1 if (df_grouped[s] == 1).sum() < n_dis}
    diff0 = {s for s in diff0 if (df_grouped[s] == 0).sum() < n_dis}

    two_sided = sorted(diff1 & diff0) # old mode
    one_sided = sorted((diff1 | diff0) - (diff1 & diff0))

    # Output 2: Important Symptoms (Two-Sided vs. One-Sided)
    print("Two-sided hard symptoms (1 vs 0):", ", ".join(two_sided) if two_sided else "(none)")
    print("One-sided hard symptoms (1 or 0 vs irrelevant/optional):", ", ".join(one_sided) if one_sided else "(none)")
    print()

    # Output 3: Symptom / Disorder Pairings
    symptoms_to_check = two_sided if two_sided else one_sided
    for s in symptoms_to_check:
        dis1 = sorted(df_grouped.loc[df_grouped[s] == 1, "disorder"].tolist())
        dis0 = sorted(df_grouped.loc[df_grouped[s] == 0, "disorder"].tolist())
        dis_irr = sorted(df_grouped.loc[df_grouped[s].isna(), "disorder"].tolist())
        dis_opt = sorted(
            f"{row['disorder']}: {row[s]:.2f}"
            for _, row in df_grouped.iterrows()
            if pd.notna(row[s]) and row[s] not in (0, 1)
        )

        parts = []
        if dis0:
            parts.append(f"PRESENT excludes {', '.join(dis0)}")
        if dis1:
            parts.append(f"ABSENT excludes {', '.join(dis1)}")
        if dis_irr:
            parts.append(f"irrelevant to {', '.join(dis_irr)}")
        if dis_opt:
            parts.append(f"optional in {', '.join(dis_opt)}")
        print(f"Check {s}: " + " | ".join(parts))
