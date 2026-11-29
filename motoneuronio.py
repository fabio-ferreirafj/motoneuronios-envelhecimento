# -*- coding: utf-8 -*-
"""Núcleo de simulação do motoneurônio (NEURON), um processo por simulação.

Base: Powers & Heckman (2015, J Neurophysiol 114:184-198; ModelDB 183949), população 'standard' e os MOD/HOC
originais. Extensões (todas desligadas nos valores padrão, o que reproduz o projeto original bit a bit):
  km_scale      corrente lenta de K (km_hu) da população SlowM do mesmo ModelDB, escalada
  ahp_gk_scale  escala de gkcamax do mAHP (soma e dendrito proximal)
  std_e, tau_e  ruído por segmento do Gfluctdv (Destexhe et al. 2001; τ 20 ms como Powers & Heckman 2017)
  common_sd     entrada comum: processo de Ornstein-Uhlenbeck multiplicando o comando (extensão deste trabalho)
  inib_ratio    inibição proporcional à excitação (push-pull; Powers & Heckman 2017)
  gain_c/gain_a ganho de entrada por célula (distribuição da entrada no pool; extensão deste trabalho)
  protocol      'triangulo' (projeto original), 'trapezio' ou 'perfil' (nós [t, multex] interpolados)
Cada simulação fica em cache (hash dos parâmetros + VERSION), compatível com calibrar_modelo.py.
"""
from pathlib import Path
import hashlib, json, os, sys, time
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np

VERSION = '1.0.0'          # entra na chave do cache: não altere sem querer invalidar o cache
ENTRADA_MS = 0.025         # amostragem do comando (igual ao projeto original)
KM_SLOWM = dict(soma=0.004, is_=0.02, axonhillock=0.02, a0=4e-5)   # SlowM_*.hoc (igual nas 20 células)
TAU_E = 20.
DT_BUSCA = 0.025


def _load_mechanisms(h, src):
    mt = h.MechanismType(0); nm = h.ref('')
    for i in range(int(mt.count())):
        mt.select(i); mt.selected(nm)
        if nm[0] == 'mAHP': return
    for p in [src / 'nrnmech.dll', src / 'x86_64' / 'libnrnmech.so', src / 'x86_64' / '.libs' / 'libnrnmech.so',
              src / 'arm64' / 'libnrnmech.dylib']:
        if p.is_file():
            h.nrn_load_dll('./' + p.relative_to(src).as_posix()); return
    raise FileNotFoundError(f'MODs compilados não encontrados em {src} (nrnmech.dll)')


def command(P):
    n = lambda ms: int(round(ms / ENTRADA_MS))
    if P['protocol'] == 'triangulo':          # protocolo do projeto (0 -> 10 -> 0, 22 s)
        return np.r_[np.zeros(40000), np.linspace(0, 10, 400001), np.linspace(10, 0, 400001), np.zeros(40000)]
    if P['protocol'] == 'perfil':             # comando arbitrário: nós (t em s, multex) interpolados linearmente
        tk = np.array([k[0] for k in P['knots']]); vk = np.array([k[1] for k in P['knots']])
        return np.interp(np.arange(n(duration_ms(P)) + 2) * ENTRADA_MS / 1000., tk, vk)
    L, r, pl = P['level'], P['ramp_s'] * 1000, P['plateau_s'] * 1000
    return np.r_[np.zeros(n(1000)), np.linspace(0, L, n(r) + 1), np.full(n(pl), L), np.linspace(L, 0, n(r) + 1), np.zeros(n(1000))]


def common_noise(P, n):
    """Entrada comum: processo de Ornstein-Uhlenbeck (desvio relativo common_sd, τ common_tau ms), amostrado
    a 0,025 ms e semeado por 'seed'; multiplica o comando inteiro (mesma flutuação em todos os compartimentos)."""
    rng = np.random.default_rng(1000 + int(P['seed'])); a = np.exp(-ENTRADA_MS / P['common_tau'])
    e = rng.standard_normal(n) * P['common_sd'] * np.sqrt(1 - a * a); x = np.empty(n); x[0] = rng.standard_normal() * P['common_sd']
    for k in range(1, n): x[k] = a * x[k - 1] + e[k]
    return x


def duration_ms(P):
    return 22000. if P['protocol'] == 'triangulo' else 2000. + 2000. * P['ramp_s'] + 1000. * P['plateau_s']


def phases_s(P):
    if P['protocol'] == 'triangulo': return np.array([1., 11., 11., 21.])
    r, pl = P['ramp_s'], P['plateau_s']; return np.array([1., 1 + r, 1 + r + pl, 1 + 2 * r + pl])


def _simular_processo(P, src):
    """Executa uma simulação num processo novo. Devolve os tempos de disparo (ms)."""
    src = Path(src); os.chdir(src)
    try:   # silencia a saída do hoc ("Setting random generator...") deste processo; erros continuam no stderr
        fd = os.open(os.devnull, os.O_WRONLY); os.dup2(fd, 1)
    except OSError:
        pass
    from neuron import h
    h.load_file('stdrun.hoc'); _load_mechanisms(h, src)
    h.CVode().active(0); h.secondorder = 0; h.ParallelContext().nthread(1)
    h.xopen('FRMot3dendNaHH.hoc')
    if P['km_scale'] > 0:                       # população SlowM: km_hu em soma, is e axonhillock
        for sec in (h.soma, getattr(h, 'is'), h.axonhillock): sec.insert('km_hu')
    hoc = Path('Model hoc files and output') / 'standard' / f"standard_{P['cell']}" / f"standard_{P['cell']}.hoc"
    h.xopen(hoc.as_posix())
    h.celsius = 37.; h.dt = P['dt']; h.steps_per_ms = 1 / P['dt']; h.tstop = duration_ms(P); h.v_init = -65.
    if P['km_scale'] > 0:
        h.soma.gbar_km_hu = KM_SLOWM['soma'] * P['km_scale']
        getattr(h, 'is').gbar_km_hu = KM_SLOWM['is_'] * P['km_scale']
        h.axonhillock.gbar_km_hu = KM_SLOWM['axonhillock'] * P['km_scale']
        h.a0_km_hu = KM_SLOWM['a0']
    for sec in h.allsec():
        for seg in sec:
            if hasattr(seg, 'na3rp'): seg.na3rp.ar = P['ar']
            if hasattr(seg, 'naps'): seg.naps.ar = P['ar']
            if hasattr(seg, 'L_Ca'): seg.L_Ca.gcabar *= P['cal_factor']
            if hasattr(seg, 'mAHP'):
                seg.mAHP.gkcamax *= P['ahp_gk_scale']
                if P['ahp_tau_scale'] != 1.: seg.mAHP.taur *= P['ahp_tau_scale']
        if sec.name() in ['soma', 'd1', 'd2', 'd3']:
            sec.insert('Gfluctdv')
            for seg in sec:
                m = seg.Gfluctdv; m.g_e0 = 1e-5; m.g_i0 = 1e-5
                m.std_e = P['std_e']; m.std_i = 0.; m.tau_e = P['tau_e'] if P['std_e'] > 0 else .5; m.tau_i = 2.
                m.E_e = 0.; m.E_i = -75.
    ramp = command(P)
    drive = ramp if P['common_sd'] <= 0 else ramp * np.maximum(1 + common_noise(P, len(ramp)), 0.)
    g_cel = P['gain_c'] if P['gain_c'] is not None else (1. + P['gain_a'] * P['cell'] / 19.)   # ganho de entrada da célula
    drive = drive * g_cel
    ve = h.Vector(drive); vi = h.Vector(ramp * P['inib_ratio'] * g_cel)   # inibição ∝ excitação (push-pull)
    ve.play(h._ref_multex_Gfluctdv, ENTRADA_MS); vi.play(h._ref_multin_Gfluctdv, ENTRADA_MS)
    cnt = h.APCount(h.soma(.5)); cnt.thresh = -20.; ev = h.Vector(); cnt.record(ev)
    h.multex_Gfluctdv = 0.; h.multin_Gfluctdv = 0.
    if P['std_e'] > 0:
        sem = P['seed'] if not P.get('ruido_celula') else P['seed'] * 1000 + P['cell'] * 37 + 1 + 500 * P.get('copia', 0)
        h.setdata_Gfluctdv(h.soma(.5)); h.new_seed_Gfluctdv(float(sem))   # pool v2: ruído independente por célula
    h.finitialize(-65.)
    for stop in list(np.arange(1000, h.tstop, 1000)) + [h.tstop]:
        h.continuerun(float(stop))
    return np.array(ev.to_python(), float), h.nrnversion()


DEFAULTS = dict(protocol='trapezio', level=2.0, ramp_s=4., plateau_s=20., cell=0, ar=1., cal_factor=1.,
                km_scale=0., ahp_gk_scale=1., ahp_tau_scale=1., std_e=0., tau_e=TAU_E, common_sd=0., common_tau=20., seed=0, dt=DT_BUSCA,
                gain_a=0., knots=None, inib_ratio=1e-4, gain_c=None, ruido_celula=0, copia=0)


def params(**kw):
    P = dict(DEFAULTS); P.update(kw)
    for k in ('level', 'ramp_s', 'plateau_s', 'ar', 'cal_factor', 'km_scale', 'ahp_gk_scale', 'ahp_tau_scale', 'std_e', 'tau_e', 'common_sd', 'common_tau', 'dt', 'gain_a', 'inib_ratio'):
        P[k] = float(round(P[k], 10))
    if P['gain_c'] is not None: P['gain_c'] = float(round(P['gain_c'], 6))
    if P['knots'] is not None: P['knots'] = [[round(float(t), 4), round(float(v), 5)] for t, v in P['knots']]
    P['cell'] = int(P['cell']); P['seed'] = int(P['seed'] if (P['std_e'] > 0 or P['common_sd'] > 0) else 0)
    if P['std_e'] == 0: P['tau_e'] = TAU_E
    if P['common_sd'] == 0: P['common_tau'] = 20.
    return P


def key(P):
    Q = dict(P)
    if Q.get('common_sd', 0) == 0: Q.pop('common_sd', None); Q.pop('common_tau', None)   # compatível com o cache anterior
    if Q.get('gain_a', 0) == 0: Q.pop('gain_a', None)
    if Q.get('inib_ratio', 1e-4) == 1e-4: Q.pop('inib_ratio', None)
    if Q.get('knots') is None: Q.pop('knots', None)
    if Q.get('gain_c') is None: Q.pop('gain_c', None)
    if not Q.get('ruido_celula'): Q.pop('ruido_celula', None)
    if not Q.get('copia'): Q.pop('copia', None)
    return hashlib.sha256((json.dumps(Q, sort_keys=True) + VERSION).encode()).hexdigest()[:20]


class Simulador:
    def __init__(self, src, out, nproc):
        self.src, self.cache, self.nproc = Path(src), Path(out) / 'cache', nproc
        self.cache.mkdir(parents=True, exist_ok=True); self.n_novas = 0

    def _path(self, P): return self.cache / (key(P) + '.npz')

    def get(self, P):
        p = self._path(P)
        if p.is_file():
            with np.load(p, allow_pickle=False) as z: return z['spikes_ms'].copy()
        return None

    def run(self, Ps):
        """Executa (em paralelo) as simulações que faltam; devolve lista de trens (ms) na mesma ordem."""
        Ps = [params(**P) for P in Ps]
        todo = {key(P): P for P in Ps if self.get(P) is None}
        if todo:
            print(f'    {len(todo)} simulação(ões) nova(s) em {min(self.nproc, len(todo))} processo(s)...', flush=True)
            t0 = time.perf_counter()
            kw = dict(max_workers=min(self.nproc, len(todo)))
            if sys.version_info >= (3, 11): kw['max_tasks_per_child'] = 1     # NEURON limpo a cada simulação
            with ProcessPoolExecutor(**kw) as ex:
                futs = {ex.submit(_simular_processo, P, str(self.src)): k for k, P in todo.items()}
                for f in as_completed(futs):
                    k = futs[f]; spk, ver = f.result(); P = todo[k]
                    tmp = self.cache / (k + '.tmp.npz')
                    np.savez_compressed(tmp, spikes_ms=spk, params=json.dumps(P), neuron=ver)
                    os.replace(tmp, self.cache / (k + '.npz'))
                    (self.cache / (k + '.json')).write_text(json.dumps(P, indent=1), encoding='utf-8')
                    self.n_novas += 1
            print(f'    ok ({time.perf_counter() - t0:.0f} s)', flush=True)
        return [self.get(P) for P in Ps]


