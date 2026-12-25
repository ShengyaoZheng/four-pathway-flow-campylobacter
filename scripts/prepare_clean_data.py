import json
import re
from pathlib import Path
import numpy as np
import pandas as pd
ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'data'
CACHE = ROOT / 'raw_cache'
RES = ROOT / 'results'
PATHOGENS = ['Campylobacter', 'Salmonella', 'Shigella', 'STEC']
STATES = {155: 'CA', 156: 'CO', 157: 'CT', 158: 'GA', 159: 'MD', 154: 'MN', 160: 'NM', 161: 'NY', 162: 'OR', 163: 'TN'}
FIPS_TO_ST = {6: 'CA', 8: 'CO', 9: 'CT', 13: 'GA', 24: 'MD', 27: 'MN', 35: 'NM', 36: 'NY', 41: 'OR', 47: 'TN'}
AGES = {10: '<5', 11: '5-9', 12: '10-19', 13: '20-64', 14: '65+'}

def clean_tag(s):
    return re.sub('<[^>]+>', '', str(s))
rows_4mod, rows_pop_st, rows_pop_age = ([], [], [])
for y in range(1996, 2025):
    js = json.loads((CACHE / f'annual_summary_{y}.json').read_text(encoding='utf-8'))
    for r in js.get('PathogenByDetectionMethod') or []:
        p = clean_tag(r['Pathogen'])
        if p not in PATHOGENS:
            continue
        c1, c2, c3, c4 = (r['NumCxPos'], r['NumCxCIDTPos'], r['NumCxNegCIDTPos'], r['NumCxNtCIDTPos'])
        assert c1 + c2 + c3 + c4 == r['NumberOfCases'], f'4-mod sum mismatch {p} {y}'
        rows_4mod.append({'pathogen': p, 'year': y, 'n_cx_only': c1, 'n_cidt_cx_pos': c2, 'n_cidt_cx_neg': c3, 'n_cidt_no_culture': c4, 'n_total': r['NumberOfCases'], 'n_cx_conf': c1 + c2, 'n_unconf': c3 + c4})
    for r in js.get('PathogenBySite') or []:
        p = clean_tag(r['Pathogen'])
        if p not in PATHOGENS:
            continue
        st = FIPS_TO_ST.get(r['StateFipsCode']) or r['StateName']
        rows_pop_st.append({'pathogen': p, 'state': st, 'year': y, 'pop_state_as': r['Population'], 'n_as_site': r['NumberOfCases']})
    for r in js.get('PathogenByAge') or []:
        p = clean_tag(r['Pathogen'])
        if p not in PATHOGENS:
            continue
        rows_pop_age.append({'pathogen': p, 'year': y, 'age_id': r['DemographicId'], 'pop_age_as': r['Population'], 'n_age_as': r['NumberOfCases']})
df_4mod = pd.DataFrame(rows_4mod)
df_pop_st = pd.DataFrame(rows_pop_st)
df_pop_age = pd.DataFrame(rows_pop_age)
st_wide = pd.read_csv(DATA / 'raw_state_year.csv')
p_all = st_wide[st_wide['mode'] == 'all'].drop(columns=['mode', 'inc']).rename(columns={'n': 'n_all'})
p_cx = st_wide[st_wide['mode'] == 'cx'].drop(columns=['mode', 'inc']).rename(columns={'n': 'n_cx'})
i_all = st_wide[st_wide['mode'] == 'all'][['pathogen', 'state', 'year', 'inc']].rename(columns={'inc': 'inc_all'})
df_st = p_all.merge(p_cx, on=['pathogen', 'state', 'year']).merge(i_all, on=['pathogen', 'state', 'year'])
df_st = df_st.merge(df_pop_st, on=['pathogen', 'state', 'year'], how='left')
df_st['active'] = df_st['pop_state_as'].notna().astype(int)
df_st['pop_state'] = df_st['pop_state_as']
df_st.loc[df_st['active'] == 0, ['n_all', 'n_cx']] = np.nan
for col in ['n_all', 'n_cx', 'pop_state']:
    df_st[col] = df_st[col].astype(float)
df_st['n_unconf'] = df_st['n_all'] - df_st['n_cx']
valid = df_st['active'] == 1
assert (df_st.loc[valid, 'n_unconf'] >= 0).all(), 'negative unconfirmed state count'
df_st['n_cx_only_st'] = np.nan
for y in range(1996, 2025):
    for p in PATHOGENS:
        s_sum = df_st.loc[(df_st['year'] == y) & (df_st['pathogen'] == p) & (df_st['active'] == 1), 'n_all'].sum()
        n_nat = df_4mod.loc[(df_4mod['year'] == y) & (df_4mod['pathogen'] == p), 'n_total'].iloc[0]
        if int(s_sum) != int(n_nat):
            print(f'WARN state sum vs nat: {p} {y}: states={s_sum} nat={n_nat}')
        df_4mod.loc[(df_4mod['year'] == y) & (df_4mod['pathogen'] == p), 'sum_state_n_all'] = s_sum
    pop_year = df_pop_age.loc[(df_pop_age['year'] == y) & (df_pop_age['pathogen'] == 'Campylobacter')].groupby('age_id')['pop_age_as'].first()
    df_4mod.loc[df_4mod['year'] == y, 'pop_total'] = pop_year.sum()
df_age = pd.read_csv(DATA / 'raw_age_modality_year.csv')
a_all = df_age[df_age['mode'] == 'all'].drop(columns=['mode']).rename(columns={'n_inf': 'n_inf_all', 'n_hosp': 'n_hosp_all', 'n_death': 'n_death_all', 'n_travel': 'n_travel_all'})
a_cx = df_age[df_age['mode'] == 'cx'].drop(columns=['mode', 'age_pop_est']).rename(columns={'n_inf': 'n_inf_cx', 'n_hosp': 'n_hosp_cx', 'n_death': 'n_death_cx', 'n_travel': 'n_travel_cx'})
df_age_m = a_all.merge(a_cx, on=['pathogen', 'year', 'age_id', 'age']).merge(df_pop_age, on=['pathogen', 'year', 'age_id'], how='left')
for m in ['inf', 'hosp', 'death', 'travel']:
    df_age_m[f'n_{m}_u'] = df_age_m[f'n_{m}_all'] - df_age_m[f'n_{m}_cx']
dom_rows = []
for p in PATHOGENS:
    for y in range(2012, 2025):
        sub = df_age_m[(df_age_m['pathogen'] == p) & (df_age_m['year'] == y)]
        nat = df_4mod[(df_4mod['pathogen'] == p) & (df_4mod['year'] == y)].iloc[0]
        tr_all = sub['n_travel_all'].sum(min_count=1)
        tr_cx = sub['n_travel_cx'].sum(min_count=1)
        tr_n_na = int(sub['n_travel_all'].isna().sum() + sub['n_travel_cx'].isna().sum())
        pop_tot = nat['pop_total']
        n_all = nat['n_total']
        n_cx = nat['n_cx_conf']
        n_dom_all = n_all - tr_all if pd.notna(tr_all) else np.nan
        n_dom_cx = n_cx - tr_cx if pd.notna(tr_cx) else np.nan
        dom_rows.append({'pathogen': p, 'year': y, 'n_all': n_all, 'n_cx_conf': n_cx, 'n_unconf': nat['n_unconf'], 'n_travel_all': tr_all, 'n_travel_cx': tr_cx, 'travel_na_cells': tr_n_na, 'n_dom_all': n_dom_all, 'n_dom_cx': n_dom_cx, 'n_dom_unconf': n_dom_all - n_dom_cx, 'pop_total': pop_tot, 'inc_dom_all': n_dom_all / pop_tot * 100000.0 if pd.notna(n_dom_all) else np.nan, 'inc_dom_cx': n_dom_cx / pop_tot * 100000.0 if pd.notna(n_dom_cx) else np.nan, 'inc_all': n_all / pop_tot * 100000.0, 'inc_cx': n_cx / pop_tot * 100000.0})
df_dom = pd.DataFrame(dom_rows)
lab = pd.read_csv(DATA / 'raw_labsurvey.csv')
df_4mod.to_csv(DATA / 'tidy_national_4mod.csv', index=False)
df_st.to_csv(DATA / 'tidy_state_year.csv', index=False)
df_age_m.to_csv(DATA / 'tidy_age_year.csv', index=False)
df_dom.to_csv(DATA / 'tidy_domestic_national.csv', index=False)
lab.to_csv(DATA / 'tidy_labsurvey.csv', index=False)
st_list = [STATES[sid] for sid in sorted(STATES.keys(), key=lambda k: list(STATES.keys()).index(k))]
st_order = [STATES[k] for k in [155, 156, 157, 158, 159, 154, 160, 161, 162, 163]]
print('PREPARE DATA OK')
print('4-mod rows:', len(df_4mod), 'state rows:', len(df_st), 'age rows:', len(df_age_m))
for p in PATHOGENS:
    sub = df_dom[df_dom['pathogen'] == p]
    n_supp_h = int(df_age_m.loc[df_age_m['pathogen'] == p, 'n_hosp_u'].isna().sum())
    print(p, 'travel NA cells:', int(sub['travel_na_cells'].sum()), 'hosp U suppressed cells:', n_supp_h, '2023 dom inc:', round(sub.loc[sub['year'] == 2023, 'inc_dom_all'].iloc[0], 2))
state_hosp_path = DATA / 'state_hosp_by_pathogen.csv'
if state_hosp_path.exists():
    shp = pd.read_csv(state_hosp_path)
    out_hs = []
    for p in PATHOGENS:
        if len(shp[shp.pathogen == p]) == 0:
            continue
        sub_st = df_st[df_st.pathogen == p].merge(shp[shp.pathogen == p][['state', 'year', 'n_hosp_st', 'n_death_st']], on=['state', 'year'], how='left')
        act = sub_st[sub_st.active == 1]
        agg = act.groupby('year').agg(n=('n_all', 'sum'), hosp=('n_hosp_st', 'sum'), death=('n_death_st', 'sum'), pop=('pop_state', 'sum')).reset_index()
        dom_p = df_dom[df_dom.pathogen == p][['year', 'n_travel_all']]
        agg = agg.merge(dom_p, on='year', how='left')
        agg['pathogen_raw'] = p
        agg = agg.rename(columns={'n_travel_all': 'travel'})
        agg['hosp_rate'] = agg.hosp / agg['pop'] * 100000.0
        agg['travel_frac'] = agg.travel / agg.n
        out_hs.append(agg[['pathogen_raw', 'year', 'n', 'hosp', 'death', 'travel', 'pop', 'hosp_rate', 'travel_frac']])
    hs_out = pd.concat(out_hs, ignore_index=True).sort_values(['pathogen_raw', 'year'])
    os.makedirs(DATA / 'formal', exist_ok=True) if 'os' in dir() else (DATA / 'formal').mkdir(exist_ok=True, parents=True)
    hs_out.to_csv(DATA / 'formal' / 'national_summary_all_pathogens.csv', index=False)
    print('National hospitalization summary CSV rebuilt')
