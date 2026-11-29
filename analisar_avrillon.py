# -*- coding: utf-8 -*-
"""Análise dos dados de Avrillon et al. (2024, eLife 13:RP97085) para calibrar o modelo NEURON.

COMO USAR NO VS CODE
1. Ajuste PASTA_DADOS abaixo para a pasta que contém os arquivos *_edited.mat
   (pode ter subpastas; todas são lidas).
2. Run Python File. Dependências: numpy, scipy e h5py  (python -m pip install numpy scipy h5py).
3. Resultados em PASTA_SAIDA. Envie apenas o arquivo  pacote_leve_avrillon.zip  (poucos MB).

Os arquivos originais são somente lidos. Cada .mat é aberto, analisado e liberado da memória
antes do próximo. Um arquivo com problema é registrado em erros.csv e a análise continua.

O QUE É CALCULADO (por contração)
- Unidades únicas: duplicatas entre grades removidas pelo critério do artigo
  (>=30% dos disparos coincidentes em 0,5 ms após alinhar o atraso), mantendo a de menor CoV.
- Por unidade: limiar de recrutamento/desrecrutamento (%MVC), fase (subida/platô/descida),
  taxa nos 3 primeiros/últimos ISIs, taxa média e CV dos ISIs no platô (sem 2 s das bordas;
  ISIs >= 400 ms contados como pausas e excluídos do CV), queda da taxa ao longo do platô
  (Hann 2 s, de platô+1 s a fim-1 s), aceleração inicial a/RT do ajuste taxa = a*ln(F)+b
  na subida (como no artigo, mas por contração).
- Por par controle->teste: ΔF com Hann 2 s normalizada; critérios de Hassan et al. 2020
  (recrutamento >= 1 s, desrecrutamento >= 1,5 s), eventos do teste nas rampas, e a
  decomposição do ΔF em [subida restante, queda no platô, descida].
- Resumos por arquivo e por músculo x nível (mediana e IQR entre participantes).
"""
from pathlib import Path
import argparse, csv, json, re, sys, time, traceback, zipfile, platform
from datetime import datetime, timezone
import numpy as np

# ===== CONFIGURAÇÃO =====
PASTA_DADOS = Path('CAMINHO/PARA/Avrillon_dados')   # pasta com os *_edited.mat do figshare
PASTA_SAIDA = Path(__file__).resolve().parent / 'analise_avrillon'
PADRAO_ARQUIVOS = '*_edited.mat'
# =========================
VERSION = '1.1.1'  # v1.1: lê MATLAB v7.3 (h5py); usa edition.Dischargetimes se Distimeclean estiver vazio
DUP_FRAC, DUP_TOL_S, MAXLAG_S = .30, .0005, .010
GAP_REC_S, GAP_DES_S = 1.0, 1.5
HANN_S = 2.0
MARGEM_PLATO_S = 2.0
PAUSA_S = 0.4
FS_FORCA_LEVE = 100.  # Hz da força salva no pacote leve


# ---------- leitura ----------
def _get(obj, name, default=None):
    return getattr(obj, name, default) if obj is not None else default


def _trains_from(field, fs):
    """Aceita Distimeclean (array por grade de arrays por unidade) ou Dischargetimes (grade x unidade)."""
    out = []
    arr = np.asarray(field, dtype=object)
    if arr.ndim == 2:                      # Dischargetimes: (grades, unidades)
        cells = [(g, j, arr[g, j]) for g in range(arr.shape[0]) for j in range(arr.shape[1])]
    else:                                  # Distimeclean: (grades,) -> cada uma com as unidades
        cells = []
        for g, grid in enumerate(np.atleast_1d(arr)):
            grid = np.asarray(grid, dtype=object)
            if grid.dtype != object or grid.ndim == 0:       # grade com uma única unidade
                grid = np.array([grid], dtype=object) if np.size(grid) else np.array([], dtype=object)
            cells += [(g, j, d) for j, d in enumerate(grid)]
    for g, j, d in cells:
        if d is None: continue
        d = np.asarray(d, dtype=float).ravel()
        d = np.unique(d[np.isfinite(d)]) / fs
        if len(d) >= 10:
            out.append(dict(grid=int(g), idx=int(j), t=d))
    return out


class _H5Struct:
    """Imita o mat_struct do scipy para arquivos MATLAB v7.3 (HDF5)."""
    def __init__(self, d): self.__dict__.update(d)


def _h5_value(f, obj, depth=0):
    import h5py
    if isinstance(obj, h5py.Group):
        return _H5Struct({k: _h5_value(f, obj[k], depth + 1) for k in obj.keys()
                          if k not in ('data', 'bipolar', 'Pulsetrain', 'Pulsetrainclean', 'IPTs')})  # pula matrizes grandes
    if obj.attrs.get('MATLAB_empty', 0):
        return np.array([])
    cls = obj.attrs.get('MATLAB_class', b'')
    cls = cls.decode() if isinstance(cls, bytes) else str(cls)
    if obj.dtype == h5py.ref_dtype:                       # cell array: referências
        refs = obj[()]
        out = np.empty(refs.shape, dtype=object)
        for ix in np.ndindex(refs.shape):
            out[ix] = _h5_value(f, f[refs[ix]], depth + 1)
        out = out.T                                       # MATLAB grava em ordem de coluna
        return out.squeeze() if out.size != 1 else out.reshape(-1)
    val = obj[()]
    if cls == 'char':
        return ''.join(map(chr, np.asarray(val).ravel()))
    val = np.asarray(val).T
    return val.item() if val.size == 1 and depth > 0 and cls not in ('cell',) else np.squeeze(val)


def _load_v73(path):
    import h5py
    with h5py.File(path, 'r') as f:
        out = {}
        for var in ('edition', 'signal'):
            if var in f: out[var] = _h5_value(f, f[var])
    return out


def load(path):
    import scipy.io as sio
    with open(path, 'rb') as fh:
        head = fh.read(1024)
    is_v73 = b'MATLAB 7.3' in head[:128] or b'\x89HDF\r\n\x1a\n' in head[:1024]
    if is_v73:                                            # MATLAB v7.3 = HDF5
        try:
            import h5py  # noqa: F401
        except ImportError:
            raise ImportError('arquivo MATLAB v7.3: instale h5py  (python -m pip install h5py)') from None
        m = _load_v73(path); fmt = 'v7.3'
    else:
        m = sio.loadmat(path, squeeze_me=True, struct_as_record=False, variable_names=['edition', 'signal'])
        fmt = 'v5'
    e, s = m.get('edition'), m.get('signal')
    if s is None: raise ValueError('variável "signal" ausente')
    fs = float(np.asarray(s.fsamp).ravel()[0])
    src, trains = None, []
    # v1.1: se Distimeclean existir mas estiver vazio, tenta o próximo campo (e registra qual foi usado)
    # signal.Dischargetimes é a saída NÃO editada da decomposição (ex.: S8_10 com 131 trens): não usar.
    for obj, name in [(e, 'Distimeclean'), (e, 'Dischargetimes')]:
        f = _get(obj, name)
        if f is None or not np.size(f): continue
        tt = _trains_from(f, fs)
        if tt:
            src = f'{"edition" if obj is e else "signal"}.{name}'; trains = tt; break
    if src is None:
        raise ValueError('nenhum campo com tempos de disparo (>=10 disparos) encontrado')
    force = np.asarray(s.path, float).ravel(); target = np.asarray(s.target, float).ravel()
    del m
    return trains, force, target, fs, f'{src} ({fmt})'


def parse_name(path):
    k = re.match(r'(S\d+)_(\d+)_([A-Za-z]+)', Path(path).name)
    if not k: return dict(participant=None, level_pctMVC=None, task=None)
    return dict(participant=k.group(1), level_pctMVC=int(k.group(2)), task=k.group(3))


# ---------- utilidades ----------
def match_frac(a, b):
    i = np.searchsorted(b, a)
    d = np.concatenate([b[np.clip(i + k, 0, len(b) - 1)] - a for k in (-1, 0)])
    d = d[np.abs(d) <= MAXLAG_S]
    if len(d) < 5: return 0.
    h, edges = np.histogram(d, bins=np.arange(-MAXLAG_S, MAXLAG_S + 1e-9, DUP_TOL_S))
    aa = a + edges[np.argmax(h)] + DUP_TOL_S / 2; j = np.searchsorted(b, aa)
    near = np.minimum(np.abs(b[np.clip(j, 0, len(b) - 1)] - aa), np.abs(b[np.clip(j - 1, 0, len(b) - 1)] - aa))
    return float((near <= DUP_TOL_S).sum() / min(len(a), len(b)))


def cov_isi(t):
    isi = np.diff(t); return float(isi.std() / isi.mean())


def dedup(trains):
    alive, removed = [], 0
    for k in sorted(range(len(trains)), key=lambda k: cov_isi(trains[k]['t'])):
        if any(match_frac(trains[k]['t'], trains[q]['t']) >= DUP_FRAC for q in alive): removed += 1
        else: alive.append(k)
    return [trains[k] for k in sorted(alive)], removed


def hann_rate(s, win=HANN_S, fs=1000.):
    t = np.arange(s[0], s[-1], 1 / fs)
    if len(t) < 3: return lambda q: np.nan
    r = 1 / np.diff(s)[np.clip(np.searchsorted(s, t, side='right') - 1, 0, len(s) - 2)]
    w = np.hanning(max(int(win * fs), 3))
    sm = np.convolve(r, w, 'same') / np.convolve(np.ones_like(r), w, 'same')
    return lambda q: float(np.interp(q, t, sm, left=np.nan, right=np.nan))


def phases(target, fs):
    t = np.arange(len(target)) / fs; mx = np.nanmax(target)
    if not mx > 0: raise ValueError('alvo de força vazio')
    up0 = t[np.argmax(target > .01 * mx)]; pl0 = t[np.argmax(target >= .999 * mx)]
    pl1 = t[len(target) - 1 - np.argmax(target[::-1] >= .999 * mx)]
    dn1 = t[len(target) - 1 - np.argmax(target[::-1] > .01 * mx)]
    return up0, pl0, pl1, dn1


def _nanmean(v):
    v = np.asarray([x for x in v if x is not None], float); v = v[np.isfinite(v)]
    return float(v.mean()) if len(v) else None


def q(v, p):
    v = [x for x in v if x is not None and np.isfinite(x)]
    return float(np.percentile(v, p)) if v else None


# ---------- análise de uma contração ----------
def analyse(path):
    meta = parse_name(path)
    trains, force, target, fs, src = load(path)
    tr, nrem = dedup(trains)
    up0, pl0, pl1, dn1 = phases(target, fs)
    tf = np.arange(len(force)) / fs
    F = lambda x: float(np.interp(x, tf, force))
    units = []
    for u in tr:
        s = u['t']; isi = np.diff(s); mid = (s[1:] + s[:-1]) / 2
        plat = (mid > pl0 + MARGEM_PLATO_S) & (mid < pl1 - MARGEM_PLATO_S)
        ip = isi[plat]; ok = ip[ip < PAUSA_S]
        h = hann_rate(s)
        row = dict(**meta, file=Path(path).name, unit=f"{u['grid']}-{u['idx']}", n_spikes=len(s),
                   rec_s=s[0], des_s=s[-1],
                   rec_phase='subida' if s[0] < pl0 else ('plato' if s[0] <= pl1 else 'descida'),
                   des_phase='descida' if s[-1] > pl1 else ('plato' if s[-1] >= pl0 else 'subida'),
                   RT_pctMVC=F(s[0]), DRT_pctMVC=F(s[-1]),
                   rate_rec_3ISI_pps=float(1 / isi[:3].mean()), rate_des_3ISI_pps=float(1 / isi[-3:].mean()),
                   first_ISI_ms=1e3 * isi[0], last_ISI_ms=1e3 * isi[-1],
                   plateau_rate_pps=float(1 / ok.mean()) if len(ok) > 10 else None,
                   plateau_CV_ISI=float(ok.std() / ok.mean()) if len(ok) > 10 else None,
                   plateau_pauses=int((ip >= PAUSA_S).sum()),
                   plateau_drop_pps=None, accel_init_pps_per_pctMVC=None, log_fit_a=None)
        if s[0] < pl0 - 1 and s[-1] > pl1 + 1:
            row['plateau_drop_pps'] = h(pl0 + 1) - h(pl1 - 1)
        if row['rec_phase'] == 'subida':
            m = (mid < pl0) & (isi < PAUSA_S)
            Fm = np.interp(mid[m], tf, force)
            if m.sum() >= 5 and row['RT_pctMVC'] > .1 and np.all(Fm > 0):
                A = np.c_[np.log(Fm), np.ones(m.sum())]
                a, b = np.linalg.lstsq(A, 1 / isi[m], rcond=None)[0]
                row.update(log_fit_a=float(a), accel_init_pps_per_pctMVC=float(a / row['RT_pctMVC']))
        units.append(row)
    pairs = []
    H = {id(u): hann_rate(u['t']) for u in tr}
    for c in tr:
        for t in tr:
            if c is t or not c['t'][0] < t['t'][0] or not c['t'][-1] > t['t'][-1]: continue
            gr, gd = t['t'][0] - c['t'][0], c['t'][-1] - t['t'][-1]
            rc = H[id(c)]; a, b = rc(t['t'][0]), rc(t['t'][-1])
            A_, B_ = (rc(pl0 + 1), rc(pl1 - 1)) if c['t'][0] < pl0 - 1 and t['t'][0] < pl0 - 1 else (np.nan, np.nan)
            pairs.append(dict(**meta, file=Path(path).name, control=f"{c['grid']}-{c['idx']}",
                              test=f"{t['grid']}-{t['idx']}", gap_rec_s=gr, gap_des_s=gd,
                              hassan_ok=bool(gr >= GAP_REC_S and gd >= GAP_DES_S),
                              test_rec_in_ramp=bool(t['t'][0] < pl0), test_des_in_ramp=bool(t['t'][-1] > pl1),
                              DeltaF_pps=a - b, part_ramp_up=a - A_, part_plateau=A_ - B_, part_ramp_down=B_ - b))
    # força reamostrada para o pacote leve
    step = max(int(round(fs / FS_FORCA_LEVE)), 1)
    light = dict(force_pctMVC=force[::step].astype(np.float32), target_pctMVC=target[::step].astype(np.float32),
                 force_fs=np.float64(fs / step), phases_s=np.array([up0, pl0, pl1, dn1]),
                 unit_names=np.array([f"{u['grid']}-{u['idx']}" for u in tr]),
                 **{f"spk_{u['grid']}_{u['idx']}": u['t'].astype(np.float64) for u in tr})
    info = dict(**meta, file=Path(path).name, source_field=src, fs=fs, trains_total=len(trains),
                duplicates_removed=nrem, unique_units=len(tr), ramp_up_s=pl0 - up0, plateau_s=pl1 - pl0,
                ramp_down_s=dn1 - pl1, peak_force_pctMVC=float(np.nanmax(force)))
    return info, units, pairs, light


# ---------- resumos ----------
def summarise_file(info, units, pairs):
    ok = [p for p in pairs if p['hassan_ok'] and p['test_rec_in_ramp'] and p['test_des_in_ramp']]
    tests = sorted({p['test'] for p in ok})
    per_test = [np.mean([p['DeltaF_pps'] for p in ok if p['test'] == t]) for t in tests]
    ramp_units = [u for u in units if u['rec_phase'] == 'subida' and u['des_phase'] == 'descida']
    g = lambda key, src=units: [u[key] for u in src]
    row = dict(info)
    for key in ['plateau_CV_ISI', 'plateau_rate_pps', 'rate_rec_3ISI_pps', 'rate_des_3ISI_pps',
                'plateau_drop_pps', 'accel_init_pps_per_pctMVC', 'RT_pctMVC']:
        row[key + '_median'] = q(g(key), 50)
        row[key + '_q25'] = q(g(key), 25); row[key + '_q75'] = q(g(key), 75)
    row['hysteresis_DRT_minus_RT_median'] = q([u['DRT_pctMVC'] - u['RT_pctMVC'] for u in ramp_units], 50)
    row.update(units_recruited_in_plateau=sum(u['rec_phase'] == 'plato' for u in units),
               pairs_total=len(pairs), pairs_valid=len(ok), test_units_valid=len(tests),
               DeltaF_per_test_mean=float(np.mean(per_test)) if per_test else None,
               DeltaF_per_test_sd=float(np.std(per_test, ddof=1)) if len(per_test) > 1 else None,
               DeltaF_part_plateau_mean=_nanmean([p['part_plateau'] for p in ok]))
    return row


def summarise_levels(files):
    rows = []
    keys = [k for k in files[0] if k.endswith('_median')] + ['DeltaF_per_test_mean', 'DeltaF_part_plateau_mean']
    for task, level in sorted({(f['task'], f['level_pctMVC']) for f in files}, key=lambda x: (str(x[0]), x[1] or 0)):
        ff = [f for f in files if f['task'] == task and f['level_pctMVC'] == level]
        row = dict(task=task, level_pctMVC=level, n_files=len(ff), participants=';'.join(sorted({str(f['participant']) for f in ff})),
                   units_total=sum(f['unique_units'] for f in ff), test_units_valid_total=sum(f['test_units_valid'] for f in ff))
        for k in keys:
            v = [f[k] for f in ff]
            row[k.replace('_median', '') + '_between_median'] = q(v, 50)
            row[k.replace('_median', '') + '_between_q25'] = q(v, 25)
            row[k.replace('_median', '') + '_between_q75'] = q(v, 75)
        rows.append(row)
    return rows


def write_csv(path, rows):
    keys = list(dict.fromkeys(k for r in rows for k in r)) or ['status']
    with path.open('w', newline='', encoding='utf-8-sig') as f:
        w = csv.DictWriter(f, keys); w.writeheader(); w.writerows(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--dados', type=Path, default=PASTA_DADOS)
    ap.add_argument('--saida', type=Path, default=PASTA_SAIDA)
    ap.add_argument('--padrao', default=PADRAO_ARQUIVOS)
    a = ap.parse_args()
    dados, out = a.dados.resolve(), a.saida.resolve()
    if not dados.is_dir(): sys.exit(f'Pasta de dados não encontrada: {dados}\nAjuste PASTA_DADOS no início do script.')
    if out == dados or dados in out.parents: sys.exit('Escolha uma pasta de saída fora da pasta de dados.')
    files = sorted(dados.rglob(a.padrao))
    if not files: sys.exit(f'Nenhum arquivo {a.padrao} em {dados}')
    out.mkdir(parents=True, exist_ok=True); (out / 'trens').mkdir(exist_ok=True)
    print(f'{len(files)} arquivos. Saída: {out}', flush=True)
    U, P, FS, ERR = [], [], [], []
    t0 = time.perf_counter()
    for i, f in enumerate(files, 1):
        print(f'[{i}/{len(files)}] {f.name} ... ', end='', flush=True)
        try:
            info, units, pairs, light = analyse(f)
            U += units; P += pairs; FS.append(summarise_file(info, units, pairs))
            np.savez_compressed(out / 'trens' / (f.stem + '.npz'), **light)
            print(f"{info['unique_units']} unidades, {FS[-1]['pairs_valid']} pares válidos "
                  f"({time.perf_counter() - t0:.0f} s)", flush=True)
        except Exception as e:
            ERR.append(dict(file=str(f), error=repr(e), trace=traceback.format_exc(limit=3)))
            print('ERRO:', e, flush=True)
    write_csv(out / 'unidades.csv', U)
    write_csv(out / 'pares_deltaF.csv', [p for p in P if p['hassan_ok']])   # só pares válidos (arquivo menor)
    write_csv(out / 'resumo_por_arquivo.csv', FS)
    write_csv(out / 'erros.csv', ERR)
    if FS: write_csv(out / 'resumo_por_nivel.csv', summarise_levels(FS))
    manifest = dict(version=VERSION, created_utc=datetime.now(timezone.utc).isoformat(), python=sys.version,
                    platform=platform.platform(), numpy=np.__version__, data_folder=str(dados),
                    files=[dict(name=f.name, bytes=f.stat().st_size) for f in files], errors=len(ERR),
                    criteria=dict(dup_frac=DUP_FRAC, dup_tol_s=DUP_TOL_S, gap_rec_s=GAP_REC_S, gap_des_s=GAP_DES_S,
                                  hann_s=HANN_S, plateau_margin_s=MARGEM_PLATO_S, pause_s=PAUSA_S))
    (out / 'manifesto.json').write_text(json.dumps(manifest, indent=2, ensure_ascii=False), encoding='utf-8')
    zp = out / 'pacote_leve_avrillon.zip'
    with zipfile.ZipFile(zp, 'w', zipfile.ZIP_DEFLATED) as z:
        for p in sorted(out.rglob('*')):
            if p.is_file() and p != zp: z.write(p, p.relative_to(out))
    print(f'\nConcluído: {len(FS)} arquivos analisados, {len(ERR)} com erro.')
    print(f'Envie: {zp}  ({zp.stat().st_size / 1e6:.1f} MB)')


if __name__ == '__main__':
    main()
