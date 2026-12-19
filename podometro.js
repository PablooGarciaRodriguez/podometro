// =====================================================================
//  podometro.js — Núcleo de procesado de señal del podómetro
//  TDA · Trabajo del 2º parcial · Tema C1
//
//  Cadena:  acelerómetro (muestreo NO uniforme)
//           → remuestreo a rejilla uniforme (fs = 50 Hz, interpolación lineal)
//           → módulo |a| = sqrt(x² + y² + z²)
//           → filtro FIR paso banda 0,5–3 Hz (ventana de Hamming, orden 150)
//           → detección de picos (umbral adaptativo + periodo refractario)
//           → confirmación por regularidad de la zancada (5 picos, ±15 %)
//           → cadencia por autocorrelación (ventana de 5 s)
//           → ampliaciones: andar/correr (≥140 pasos/min) y distancia
//
//  Todo está programado a mano (sin librerías): es el "bloque de señal
//  explícito" que se valida frente a MATLAB (fir1 + filter).
// =====================================================================

const CONFIG = {
  fs: 50,              // Hz, frecuencia de la rejilla uniforme
  ordenFIR: 150,       // orden N → N+1 coeficientes, retardo N/2 muestras (1,5 s)
  f1: 0.5,             // Hz, borde inferior de la banda de paso
  f2: 3.0,             // Hz, borde superior de la banda de paso
  umbralMin: 1.5,      // m/s², umbral mínimo (elegido con el barrido: elimina gestos)
  kUmbral: 0.6,        // umbral = max(umbralMin, kUmbral · RMS de los últimos 2 s)
  ventanaRMS: 2.0,     // s
  refractario: 0.3,    // s, tiempo mínimo entre pasos (máx. 200 pasos/min)
  tolZancada: 0.15,    // ±15 % para CONFIRMAR la marcha (barrido)
  tolZancadaConf: Infinity, // con la marcha confirmada no se exige regularidad
                            // (con ±40 % se perdían pasos al saltarse uno débil)
  nConf: 5,            // picos seguidos para confirmar
  cadCorrer: 140,      // pasos/min: por encima se considera que se corre
  altura: 1.75,        // m, altura del usuario (para estimar la longitud del paso)
  kAndar: 0.415,       // longitud del paso andando ≈ 0,415 · altura
  kCorrer: 0.60,       // longitud del paso corriendo ≈ 0,60 · altura (estimación)
  ventanaCad: 5.0,     // s, ventana para la cadencia
  lagMin: 0.25,        // s → 240 pasos/min
  lagMax: 0.75,        // s → 80 pasos/min (evita confundir paso con zancada)
};

// ---------------------------------------------------------------------
// Diseño FIR paso banda por el método de las ventanas (Tema 1)
// Igual que fir1(N, [f1 f2]/(fs/2)) de MATLAB con ventana de Hamming:
//   h_d[m] = [sen(ω2·m) − sen(ω1·m)] / (π·m),  m = n − N/2
//   h[n]   = h_d[m] · w[n],  w[n] = 0,54 − 0,46·cos(2πn/N)
//   y se escala para que |H| = 1 en el centro de la banda de paso.
// ---------------------------------------------------------------------
function disenarFIR(N, f1, f2, fs) {
  const w1 = 2 * Math.PI * f1 / fs;
  const w2 = 2 * Math.PI * f2 / fs;
  const h = new Float64Array(N + 1);
  for (let n = 0; n <= N; n++) {
    const m = n - N / 2;
    const hd = (m === 0) ? (w2 - w1) / Math.PI
                         : (Math.sin(w2 * m) - Math.sin(w1 * m)) / (Math.PI * m);
    const w = 0.54 - 0.46 * Math.cos(2 * Math.PI * n / N);
    h[n] = hd * w;
  }
  // Normalización: ganancia unidad en la frecuencia central
  const w0 = (w1 + w2) / 2;
  let re = 0, im = 0;
  for (let n = 0; n <= N; n++) { re += h[n] * Math.cos(w0 * n); im -= h[n] * Math.sin(w0 * n); }
  const g = Math.hypot(re, im);
  for (let n = 0; n <= N; n++) h[n] /= g;
  return h;
}

class Podometro {
  constructor(cfg = {}) {
    this.c = Object.assign({}, CONFIG, cfg);
    this.h = disenarFIR(this.c.ordenFIR, this.c.f1, this.c.f2, this.c.fs);
    this.reiniciar();
  }

  reiniciar() {
    const c = this.c;
    this.Ts = 1 / c.fs;
    this.prev = null;          // última muestra cruda {t, x, y, z}
    this.tSig = null;          // instante del siguiente punto de la rejilla
    this.nUnif = 0;            // nº de muestras uniformes generadas
    // FIR: buffer circular de entrada
    this.L = this.h.length;
    this.bufX = new Float64Array(this.L);
    this.pos = 0;
    // Salida filtrada (historial para picos, RMS, cadencia y gráfica)
    this.Hlen = Math.round(10 * c.fs);           // 10 s de historial
    this.y = new Float64Array(this.Hlen);
    this.ny = 0;                                 // nº total de salidas
    // RMS móvil
    this.Nrms = Math.round(c.ventanaRMS * c.fs);
    this.sumCuad = 0;
    // Picos
    this.Nref = Math.round(c.refractario * c.fs);
    this.ultimoPaso = -Infinity;
    this.pasos = 0;
    this.indicesPasos = [];
    this.cadencia = 0;
    this.umbral = c.umbralMin;
    // Arranque del filtro: no se cuentan pasos hasta llenar el FIR
    this.nArranque = this.L;
    // Versión 2: confirmación por regularidad de la zancada
    this.v2 = { buf: [], conf: false, ultimo: null };
    this.pasosV2 = 0;
    this.indicesV2 = [];
    this.sumInt = 0; this.nInt = 0;   // para la cadencia media de la sesión
    // Ampliaciones: actividad (andar/correr) y distancia
    this.cadPasos = 0;      // cadencia de los últimos pasos (pasos/min)
    this.corriendo = false;
    this.distancia = 0;     // m
    this.pasosCorriendo = 0;
  }

  // Valor de y con índice absoluto k (debe estar en el historial)
  Y(k) { return this.y[k % this.Hlen]; }

  // -------------------------------------------------------------------
  // Entrada: una muestra cruda del sensor (t en segundos, x,y,z en m/s²)
  // Devuelve el nº de muestras uniformes procesadas.
  // -------------------------------------------------------------------
  push(t, x, y, z) {
    const actual = { t, x, y, z };
    let procesadas = 0;
    if (this.prev === null) {           // primera muestra: inicia la rejilla
      this.prev = actual;
      this.t0 = t;
      this.tSig = t;
    }
    // Remuestreo (Tema 2): interpolación lineal entre prev y actual
    // en los instantes t0 + n·Ts que caen en (prev.t, actual.t]
    while (this.tSig <= t) {
      const p = this.prev;
      const dt = actual.t - p.t;
      const a = dt > 0 ? (this.tSig - p.t) / dt : 0;
      const xi = p.x + a * (actual.x - p.x);
      const yi = p.y + a * (actual.y - p.y);
      const zi = p.z + a * (actual.z - p.z);
      this._procesarUniforme(Math.sqrt(xi * xi + yi * yi + zi * zi));
      this.nUnif++;
      this.tSig = this.t0 + this.nUnif * this.Ts;
      procesadas++;
    }
    this.prev = actual;
    return procesadas;
  }

  // -------------------------------------------------------------------
  // Procesado de una muestra uniforme del módulo
  // -------------------------------------------------------------------
  _procesarUniforme(m) {
    // 1) Filtro FIR: y[n] = Σ h[k]·x[n−k]   (convolución directa)
    this.bufX[this.pos] = m;
    let acc = 0, idx = this.pos;
    for (let k = 0; k < this.L; k++) {
      acc += this.h[k] * this.bufX[idx];
      idx = (idx === 0) ? this.L - 1 : idx - 1;
    }
    this.pos = (this.pos + 1) % this.L;

    // 2) Guardar salida y actualizar RMS móvil (últimos Nrms valores)
    const n = this.ny;
    if (n >= this.Nrms) { const v = this.Y(n - this.Nrms); this.sumCuad -= v * v; }
    this.y[n % this.Hlen] = acc;
    this.sumCuad += acc * acc;
    this.ny++;

    // 3) Detección de picos sobre la muestra anterior (n−1),
    //    que ya tiene vecinas a ambos lados.
    const k = n - 1;
    if (k >= 1 && k >= this.nArranque) {
      const yk = this.Y(k);
      const rms = Math.sqrt(Math.max(this.sumCuad, 0) / Math.min(this.ny, this.Nrms));
      this.umbral = Math.max(this.c.umbralMin, this.c.kUmbral * rms);
      const esMax = this.Y(k - 1) < yk && yk >= this.Y(k + 1);
      if (esMax && yk > this.umbral && (k - this.ultimoPaso) >= this.Nref) {
        this.pasos++;
        this.ultimoPaso = k;
        this.indicesPasos.push(k);
        if (this.indicesPasos.length > 400) this.indicesPasos.shift();
        this._regularidad(k);
      }
    }

    // 4) Cadencia por autocorrelación, una vez por segundo
    if (this.ny % this.c.fs === 0) this.cadencia = this._cadencia();
  }

  // -------------------------------------------------------------------
  // Cadencia: autocorrelación de los últimos 5 s de y.
  // Se busca el primer máximo local en [lagMin, lagMax] cuyo valor sea
  // ≥ 0,5 · (máximo del rango). Cadencia = 60 · fs / lag  (pasos/min).
  // -------------------------------------------------------------------
  _cadencia() {
    const c = this.c, W = Math.round(c.ventanaCad * c.fs);
    if (this.ny - this.nArranque < W) return 0;
    const ini = this.ny - W;
    const kMin = Math.round(c.lagMin * c.fs), kMax = Math.round(c.lagMax * c.fs);
    const r = new Float64Array(kMax + 2);
    for (let lag = 0; lag <= kMax + 1; lag++) {
      let s = 0;
      for (let i = ini + lag; i < this.ny; i++) s += this.Y(i) * this.Y(i - lag);
      r[lag] = s;
    }
    if (r[0] <= 0) return 0;
    let rMax = -Infinity;
    for (let lag = kMin; lag <= kMax; lag++) rMax = Math.max(rMax, r[lag]);
    if (rMax / r[0] < 0.3) return 0;          // no hay periodicidad clara (quieto)
    for (let lag = kMin; lag <= kMax; lag++) {
      if (r[lag] >= r[lag - 1] && r[lag] >= r[lag + 1] && r[lag] >= 0.5 * rMax)
        return 60 * c.fs / lag;
    }
    return 0;
  }

  // -------------------------------------------------------------------
  // Versión 2: un pico solo cuenta como paso si forma parte de una marcha
  // REGULAR. Los candidatos se guardan en un buffer hasta tener nConf
  // seguidos cuyas ZANCADAS (2 pasos) duran lo mismo (±tol); entonces se
  // confirman todos. Con la marcha confirmada se acepta cada pico mientras
  // no haya una pausa mayor que maxGap. (Igual que confirmarRegularidad.m)
  // -------------------------------------------------------------------
  _regularidad(k) {
    const maxGap = Math.round(1.5 * this.c.fs);
    const tol = this.c.tolZancada, tolC = this.c.tolZancadaConf, nConf = this.c.nConf;
    const s = this.v2, I = this.indicesV2;
    if (s.conf) {
      if (k - s.ultimo > maxGap) { s.conf = false; s.buf = [k]; return; }   // pausa
      if (isFinite(tolC) && I.length >= 3) {               // ¿sigue siendo regular?
        const zAnt = I[I.length - 1] - I[I.length - 3], zNue = k - I[I.length - 2];
        if (Math.abs(zNue - zAnt) > tolC * zAnt) {
          s.conf = false; s.buf = [I[I.length - 2], I[I.length - 1], k]; return;
        }
      }
      this._aceptarV2([k], true); return;
    }
    const b = s.buf;
    if (b.length === 0) { b.push(k); return; }
    if (k - b[b.length - 1] > maxGap) { s.buf = [k]; return; }
    const L = b.length;
    if (L >= 3) {
      const zAnt = b[L - 1] - b[L - 3], zNue = k - b[L - 2];
      if (Math.abs(zNue - zAnt) > tol * zAnt) { s.buf = [b[L - 2], b[L - 1], k]; return; }
    }
    b.push(k);
    if (b.length >= nConf) {
      const ya = new Set(I.slice(-3));                      // no contar dos veces
      const nuevos = b.filter(v => !ya.has(v));
      const continua = nuevos.length < b.length && s.ultimo !== null;
      this._aceptarV2(nuevos, continua); s.buf = []; s.conf = true;
    }
  }

  _aceptarV2(lista, continua) {
    const s = this.v2;
    for (let i = 0; i < lista.length; i++) {
      const k = lista[i];
      const prev = i > 0 ? lista[i - 1] : (continua ? s.ultimo : null);
      if (prev !== null) { this.sumInt += k - prev; this.nInt++; }
      this.indicesV2.push(k);
      this.pasosV2++;
      s.ultimo = k;
      this._actividad();
    }
    if (this.indicesV2.length > 400) this.indicesV2.splice(0, this.indicesV2.length - 400);
  }

  // ¿Se está andando ahora? (marcha confirmada y último paso hace < 1,5 s)
  marchaActiva() {
    return this.v2.conf && (this.ny - 2 - this.v2.ultimo) <= Math.round(1.5 * this.c.fs);
  }

  // -------------------------------------------------------------------
  // Ampliación: andar / correr y distancia.
  // Cadencia de los últimos 4 intervalos entre pasos confirmados (sin
  // cruzar pausas). Si supera cadCorrer → corriendo. Cada paso suma a la
  // distancia una longitud de paso proporcional a la altura.
  // -------------------------------------------------------------------
  _actividad() {
    const I = this.indicesV2, maxGap = Math.round(1.5 * this.c.fs);
    let suma = 0, n = 0;
    for (let j = I.length - 1; j > 0 && n < 4; j--) {
      const d = I[j] - I[j - 1];
      if (d > maxGap) break;
      suma += d; n++;
    }
    if (n > 0) {
      this.cadPasos = 60 * this.c.fs * n / suma;
      this.corriendo = this.cadPasos >= this.c.cadCorrer;
    }
    if (this.corriendo) this.pasosCorriendo++;
    this.distancia += this.c.altura * (this.corriendo ? this.c.kCorrer : this.c.kAndar);
  }

  actividad() {
    if (!this.marchaActiva()) return 'Quieto';
    return this.corriendo ? 'Corriendo' : 'Andando';
  }

  // Cadencia media de la sesión (solo intervalos dentro de la marcha)
  cadenciaMedia() { return this.nInt ? 60 * this.c.fs * this.nInt / this.sumInt : 0; }

  // Últimos 'seg' segundos de la salida filtrada (para la gráfica)
  ultimos(seg) {
    const N = Math.min(this.ny, Math.round(seg * this.c.fs), this.Hlen);
    const out = new Float64Array(N);
    for (let i = 0; i < N; i++) out[i] = this.Y(this.ny - N + i);
    return { datos: out, inicio: this.ny - N };
  }
}

if (typeof module !== 'undefined') module.exports = { Podometro, disenarFIR, CONFIG };
