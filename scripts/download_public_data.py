import argparse
import json
import re
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import pandas as pd
import requests
ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'data'
CACHE = ROOT / 'raw_cache'
DATA.mkdir(parents=True, exist_ok=True)
CACHE.mkdir(parents=True, exist_ok=True)
BASE = 'https://wwwn.cdc.gov/FoodNetFast'
UA = 'Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36 Chrome/124.0.0.0 Safari/537.36'
PATHOGENS = {'Campylobacter': 106, 'Salmonella': 108, 'Shigella': 105, 'STEC': 109}
STATES = {155: 'CA', 156: 'CO', 157: 'CT', 158: 'GA', 159: 'MD', 154: 'MN', 160: 'NM', 161: 'NY', 162: 'OR', 163: 'TN'}
STATES_NAME_ABBR = {'California': 'CA', 'Colorado': 'CO', 'Connecticut': 'CT', 'Georgia': 'GA', 'Maryland': 'MD', 'Minnesota': 'MN', 'New Mexico': 'NM', 'New York': 'NY', 'Oregon': 'OR', 'Tennessee': 'TN'}
AGES_MAP = {'<5': (10, '<5'), '5-9': (11, '5-9'), '10-19': (12, '10-19'), '20-64': (13, '20-64'), '65+': (14, '65+')}
_tl = threading.local()

def get_sess(ref='PathogenSurveillance'):
    if not hasattr(_tl, 's') or _tl.ref != ref:
        s = requests.Session()
        s.headers.update({'User-Agent': UA, 'Accept': 'text/html,*/*', 'Connection': 'close'})
        s.get(f'{BASE}/{ref}', timeout=25)
        s.headers.update({'Accept': 'application/json, text/javascript, */*; q=0.01', 'X-Requested-With': 'XMLHttpRequest', 'Referer': f'{BASE}/{ref}', 'Connection': 'close'})
        _tl.s = s
        _tl.ref = ref
    return _tl.s

def get_json(path, params, ref='PathogenSurveillance', check=None, tries=8):
    s = get_sess(ref)
    last = None
    for att in range(tries):
        try:
            r = s.get(f'{BASE}/{path}', params=params, timeout=30)
            if r.status_code == 200 and r.text.strip().startswith('{'):
                js = r.json()
                if check is None or check(js):
                    time.sleep(0.18)
                    return js
            last = f'HTTP {r.status_code}'
        except Exception as e:
            last = str(e)
        time.sleep(1.0 + att * 0.8)
    raise RuntimeError(f'GET failed {path}: {last}')

def n_from_tip(tip):
    if not tip:
        return None
    m = re.search('cases:\\s*([\\d,]+)', str(tip), flags=re.I)
    return int(m.group(1).replace(',', '')) if m else None

def clean_tag(s):
    return re.sub('<[^>]+>', '', str(s))

def fetch_annual_summary():
    for y in range(1996, 2025):
        fp = CACHE / f'annual_summary_{y}.json'
        if fp.exists():
            continue
        js = get_json('api/annualsummary/Results', {'year': y}, 'PathogenSurveillance/AnnualSummary', lambda j: bool(j.get('PathogenByDetectionMethod')))
        fp.write_text(json.dumps(js), encoding='utf-8')
    print('Annual summaries cached', flush=True)

def fetch_panel_one(task):
    p, pid, y, mode, excl = task
    js = get_json('PathogenSurveillance/GetChartData', [('excludeCidt', excl), ('pathogens', str(pid)), ('years', str(y))], 'PathogenSurveillance', lambda j: bool(((j.get('Data') or {}).get('Model') or {}).get('GeographicDemographicChartModel')))
    return (task, js)

def fetch_panel():
    tasks = [(p, pid, y, mode, excl) for p, pid in PATHOGENS.items() for y in range(1996, 2025) for excl, mode in [('false', 'all'), ('true', 'cx')]]
    st_rows, ag_rows = ([], [])
    with ThreadPoolExecutor(max_workers=3) as ex:
        futs = [ex.submit(fetch_panel_one, t) for t in tasks]
        for fut in as_completed(futs):
            (p, pid, y, mode, excl), js = fut.result()
            m = js['Data']['Model']
            for g in m['GeographicDemographicChartModel']['Data']:
                sname = clean_tag(g['XLabel']).replace('¶', '').strip()
                abbr = STATES_NAME_ABBR.get(sname)
                n_st = n_from_tip(g.get('Tooltip'))
                if abbr and n_st is not None:
                    st_rows.append({'pathogen': p, 'state': abbr, 'year': y, 'mode': mode, 'n': n_st, 'inc': float(g['YValue'])})
            for a in m['AgeDemographicsChartModel']['Data'] or []:
                sname = clean_tag(a.get('SeriesName', '')).strip()
                if sname not in AGES_MAP:
                    continue
                aid, alabel = AGES_MAP[sname]
                tips = a.get('Tooltips') or {}
                row_t = {k: v.get('Tooltip') if isinstance(v, dict) else str(v) for k, v in tips.items()}

                def cf(sub):
                    for k, v in row_t.items():
                        if sub in k:
                            return n_from_tip(v)
                    return None
                ag_rows.append({'pathogen': p, 'year': y, 'age_id': aid, 'age': alabel, 'mode': mode, 'n_inf': cf('Infection'), 'n_hosp': cf('Hospitalization'), 'n_death': cf('Death'), 'n_travel': cf('Travel'), 'age_pop_est': None})
    pd.DataFrame(st_rows).to_csv(DATA / 'raw_state_year.csv', index=False)
    pd.DataFrame(ag_rows).to_csv(DATA / 'raw_age_modality_year.csv', index=False)
    print('Panel raw CSVs written', flush=True)

def fetch_labsurvey():
    rows = []
    areas = [(0, 'ALL')] + [(sid, sab) for sid, sab in STATES.items()]
    for pname, pid in PATHOGENS.items():
        for aid, sab in areas:
            params = [('pathogenIds', str(pid))] + [('years', str(y)) for y in range(2012, 2023)] + [('areaId', str(aid))]
            js = get_json('LabSurvey/GetChartData', params, 'LabSurvey', lambda j: bool(((j.get('Data') or {}).get('Model') or {}).get('Q2StackedBarChart')))
            m = js['Data']['Model']

            def ymap(key):
                out = {}
                for rec in m.get(key, {}).get('Data', []):
                    mm = re.search('(20\\d\\d)', rec.get('SeriesName', ''))
                    if mm:
                        out[int(mm.group(1))] = rec
                return out
            q1, q2, q3, q4, q5 = (ymap(k) for k in ['Q1BarChart', 'Q2StackedBarChart', 'Q3StackedBarChart', 'Q4StackedBarChart', 'Q5StackedBarChart'])
            for y in range(2012, 2023):
                a1 = q1.get(y, {})
                m1 = re.search('N=(\\d+)', a1.get('XLabel', ''))
                r = {'pathogen': pname, 'area_id': aid, 'area': sab, 'year': y, 'q1_y': a1.get('YValue'), 'q1_N': int(m1.group(1)) if m1 else None}
                a2 = q2.get(y, {})
                for k, col in [('Cx', 'q2_cx'), ('CIDT', 'q2_cidt'), ('Both', 'q2_both')]:
                    r[col] = a2.get(k)
                a3 = q3.get(y, {})
                for k, col in [('Immunoassay', 'q3_immuno'), ('PCRCommercial', 'q3_pcrcomm'), ('PCRLDT', 'q3_pcrl'), ('Both', 'q3_both')]:
                    r[col] = a3.get(k)
                a4 = q4.get(y, {})
                r['q4_yes'] = a4.get('Yes') if a4.get('Yes') or a4.get('No') else None
                r['q4_no'] = a4.get('No') if a4.get('Yes') or a4.get('No') else None
                a5 = q5.get(y, {})
                for k, col in [('Isolate', 'q5_isolate'), ('Broth', 'q5_broth'), ('Stool', 'q5_stool'), ('Multiple', 'q5_multi'), ('Blood', 'q5_blood'), ('CSF', 'q5_csf'), ('NoSubmit', 'q5_none')]:
                    r[col] = a5.get(k)
                rows.append(r)
    pd.DataFrame(rows).to_csv(DATA / 'raw_labsurvey.csv', index=False)
    print('LabSurvey raw CSV written', flush=True)

def fetch_state_hosp_one(task):
    pname, pid, sid, sab, y = task
    params = [('excludeCidt', 'false'), ('pathogens', str(pid)), ('state', str(sid)), ('years', str(y))]
    js = get_json('PathogenSurveillance/GetChartData', params, 'PathogenSurveillance', lambda j: bool(((j.get('Data') or {}).get('Model') or {}).get('ByNumbersChartModel')))
    dd = js['Data']['Model']['ByNumbersChartModel']['Data'][0]
    return {'pathogen': pname, 'state': sab, 'year': y, 'n_all_st': dd['NumberOfCasesInfection'], 'n_hosp_st': dd['NumberOfCasesHospitilazation'], 'n_death_st': dd['NumberOfCasesDeath']}

def fetch_state_hosp():
    tasks = [(p, pid, sid, sab, y) for p, pid in PATHOGENS.items() for sid, sab in STATES.items() for y in range(1996, 2025)]
    rows = []
    with ThreadPoolExecutor(max_workers=3) as ex:
        futs = [ex.submit(fetch_state_hosp_one, t) for t in tasks]
        for fut in as_completed(futs):
            rows.append(fut.result())
    df = pd.DataFrame(rows).sort_values(['pathogen', 'state', 'year'])
    df.to_csv(DATA / 'state_hosp_by_pathogen.csv', index=False)
    df[df.pathogen == 'Campylobacter'][['state', 'year', 'n_all_st', 'n_hosp_st', 'n_death_st']].to_csv(DATA / 'campylo_state_hosp.csv', index=False)
    print('State hospitalization CSVs written', flush=True)

def smoke_test():
    j1 = get_json('api/annualsummary/Results', {'year': 2023}, 'PathogenSurveillance/AnnualSummary', lambda j: bool(j.get('PathogenByDetectionMethod')))
    n_campy_2023 = None
    for r in j1['PathogenByDetectionMethod']:
        if clean_tag(r['Pathogen']) == 'Campylobacter':
            n_campy_2023 = r['NumberOfCases']
    j2 = get_json('PathogenSurveillance/GetChartData', [('excludeCidt', 'false'), ('pathogens', '106'), ('years', '2023')], 'PathogenSurveillance', lambda j: bool(((j.get('Data') or {}).get('Model') or {}).get('ByNumbersChartModel')))
    inf_2023 = j2['Data']['Model']['ByNumbersChartModel']['Data'][0]['NumberOfCasesInfection']
    hsp_2023 = j2['Data']['Model']['ByNumbersChartModel']['Data'][0]['NumberOfCasesHospitilazation']
    assert n_campy_2023 == 11999 and inf_2023 == 11999 and (hsp_2023 == 2509)
    print(f'CDC live API smoke test PASSED: Campylobacter 2023 total={n_campy_2023}, infections={inf_2023}, hospitalizations={hsp_2023}')
if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--smoke-test', action='store_true')
    args = ap.parse_args()
    if args.smoke_test:
        smoke_test()
    else:
        fetch_annual_summary()
        fetch_labsurvey()
        fetch_panel()
        fetch_state_hosp()
        print('PUBLIC DATA DOWNLOAD COMPLETED')
