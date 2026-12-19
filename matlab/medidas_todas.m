%% =====================================================================
%  MEDIDAS DE TODAS LAS GRABACIONES — TDA · Podómetro (C1)
%
%  Pasa TODAS las grabaciones por la misma cadena del prototipo y saca
%  las tablas de resultados para la memoria:
%    Tabla 1: pasos detectados FIR vs IIR, error y cadencia
%    Tabla 2: efecto de la frecuencia de muestreo (10 / 25 / 50 Hz),
%             con y sin filtro antialiasing (Tema 2)
%    Tabla 3: coste y retardo de los filtros FIR vs IIR (Tema 1)
%  Las tablas se guardan también en CSV en la carpeta resultados/.
% ======================================================================
clear; close all; clc;

% Rutas relativas: ejecutar con la carpeta actual de MATLAB en matlab/ del repositorio.
carpeta  = fullfile('..', 'datos', 'MobileSensorData');
salida   = fullfile('..', 'resultados');     % tablas de resultados
archivos = {'mano_100.mat', '100_bolsillo.mat', 'lento_30seg.mat', ...
            'rapido_30seg.mat', 'correr_57pasos_20seg.mat', ...
            'quieto_20seg.mat', 'falsos_20seg.mat'};
reales   = [100 100 48 65 57 0 0].';
recorte  = 1.0;                             % s quitados al principio y al final

fs = 50; ordenFIR = 150; f1 = 0.5; f2 = 3;

%% ---------------- TABLA 1: todas las grabaciones ---------------------
N = numel(archivos);
[pFIR, pIIR, pV2, cadDet, cadAC, cadFFT] = deal(zeros(N,1));
for i = 1:N
    [t, ax, ay, az] = cargar(fullfile(carpeta, archivos{i}), recorte);
    m = remuestrear(t, ax, ay, az, fs);
    R = procesar(m, fs, ordenFIR, f1, f2);
    pFIR(i) = R.pasosFIR;  pIIR(i) = R.pasosIIR;  pV2(i) = R.pasosV2;
    cadDet(i) = R.cadDet;  cadAC(i) = R.cadAC;  cadFFT(i) = R.cadFFT;
end
errFIR = 100*(pFIR - reales)./reales;  errFIR(reales == 0) = NaN;
errIIR = 100*(pIIR - reales)./reales;  errIIR(reales == 0) = NaN;
errV2  = 100*(pV2  - reales)./reales;  errV2(reales == 0)  = NaN;

T1 = table(string(archivos(:)), reales, pFIR, round(errFIR,1), pIIR, round(errIIR,1), ...
           pV2, round(errV2,1), round(cadDet,1), round(cadAC,1), round(cadFFT,1), ...
           'VariableNames', {'Grabacion','Reales','FIR','ErrFIR_pct','IIR','ErrIIR_pct', ...
                             'V2','ErrV2_pct','Cad_pasos','Cad_autocorr','Cad_FFT'});
fprintf('\n=== TABLA 1: pasos y cadencia (fs = %d Hz) ===\n', fs);
fprintf('V2 = FIR + confirmación por regularidad (5 pasos seguidos con zancadas parecidas)\n');
fprintf('(En quieto y falsos el error %% no existe: el nº de pasos detectados son FALSOS POSITIVOS)\n\n');
disp(T1);
writetable(T1, fullfile(salida, 'tabla1_pasos.csv'));

%% ------------- TABLA 2: frecuencia de muestreo (Tema 2) --------------
% Se parte de la señal a 100 Hz y se baja a 10, 25 y 50 Hz de dos formas:
%   - SIN antialiasing: tomando muestras (interp1 directo) → puede haber aliasing
%   - CON antialiasing: resample(), que filtra paso bajo antes de diezmar
% El orden del FIR se escala para mantener la misma duración (3 s).
fsTest = [10 25 50];
casos  = {'mano_100.mat', '100_bolsillo.mat', 'correr_57pasos_20seg.mat'};
realesC = [100 100 57];
filas = {};
for c = 1:numel(casos)
    [t, ax, ay, az] = cargar(fullfile(carpeta, casos{c}), recorte);
    m100 = remuestrear(t, ax, ay, az, 100);               % rejilla uniforme a 100 Hz
    for f = fsTest
        orden = 3*f;
        mSin = m100(1:100/gcd(100,f):end);                 % sin antialiasing
        if mod(100, f) ~= 0                                % (por si f no divide a 100)
            mSin = remuestrear(t, ax, ay, az, f);
        end
        mCon = resample(m100, f, 100);                     % con antialiasing
        Rs = procesar(mSin, f, orden, f1, f2);
        Rc = procesar(mCon, f, orden, f1, f2);
        filas(end+1,:) = {string(casos{c}), realesC(c), f, Rs.pasosFIR, Rc.pasosFIR}; %#ok<SAGROW>
    end
end
T2 = cell2table(filas, 'VariableNames', {'Grabacion','Reales','fs_Hz','FIR_sin_antialias','FIR_con_antialias'});
fprintf('\n=== TABLA 2: efecto de la frecuencia de muestreo ===\n\n');
disp(T2);
writetable(T2, fullfile(salida, 'tabla2_muestreo.csv'));

%% ------------- TABLA 3: coste y retardo de los filtros ---------------
h = fir1(ordenFIR, [f1 f2]/(fs/2), 'bandpass', hamming(ordenFIR+1));
[b, a] = butter(2, [f1 f2]/(fs/2), 'bandpass');
gdI = grpdelay(b, a, [1.5 2.0], fs);                      % retardo en la banda de los pasos
T3 = table(["FIR Hamming orden 150"; "IIR Butterworth (4 polos)"], ...
           [numel(h); numel(b) + numel(a) - 1], ...
           [ordenFIR/2/fs; mean(gdI)/fs], ...
           [20*log10(abs(sum(h))); -Inf], ...
           'VariableNames', {'Filtro','Mult_por_muestra','Retardo_s','Ganancia_0Hz_dB'});
fprintf('\n=== TABLA 3: coste y retardo de los filtros ===\n\n');
disp(T3);
writetable(T3, fullfile(salida, 'tabla3_filtros.csv'));

fprintf('\nTablas guardadas en: %s\n', salida);

%% ====================== FUNCIONES LOCALES ============================
function [t, x, y, z] = cargar(archivo, recorte)
    S = load(archivo);
    A = S.Acceleration;
    t = seconds(A.Timestamp - A.Timestamp(1));
    x = A.X; y = A.Y; z = A.Z;
    [t, iu] = unique(t); x = x(iu); y = y(iu); z = z(iu);
    dentro = t >= t(1) + recorte & t <= t(end) - recorte;
    t = t(dentro); x = x(dentro); y = y(dentro); z = z(dentro);
end

function m = remuestrear(t, x, y, z, fs)
% Interpolación lineal a una rejilla uniforme y módulo
    tg = (t(1) : 1/fs : t(end)).';
    m = sqrt(interp1(t,x,tg).^2 + interp1(t,y,tg).^2 + interp1(t,z,tg).^2);
end

function R = procesar(m, fs, ordenFIR, f1, f2)
    h = fir1(ordenFIR, [f1 f2]/(fs/2), 'bandpass', hamming(ordenFIR+1));
    [b, a] = butter(2, [f1 f2]/(fs/2), 'bandpass');
    yF = filter(h, 1, m);
    yI = filter(b, a, m);
    par = struct('umbralMin',0.5,'kUmbral',0.6,'Nrms',round(2*fs),'Nref',round(0.3*fs));
    pF = detectarPasos(yF, par, ordenFIR+1);
    pI = detectarPasos(yI, par, ordenFIR+1);
    R.pasosFIR = numel(pF);
    R.pasosIIR = numel(pI);
    R.pasosV2  = numel(confirmarRegularidad(pF, fs));
    if numel(pF) > 2
        R.cadDet = 60*fs*(numel(pF)-1)/(pF(end)-pF(1));
    else
        R.cadDet = NaN;
    end
    % Cadencia en ventanas de 5 s, una por segundo, solo donde hay periodicidad
    W = round(5*fs); ca = []; cf = [];
    for k = (ordenFIR+1+W) : fs : numel(yF)
        seg = yF(k-W+1 : k);
        c = cadenciaAutocorr(seg, fs);
        if c > 0
            ca(end+1) = c;                                %#ok<AGROW>
            cf(end+1) = cadenciaFFT(seg, fs, f1, f2);     %#ok<AGROW>
        end
    end
    R.cadAC  = median(ca);       % NaN si no hay ninguna ventana con pasos
    R.cadFFT = median(cf);
end

function idx = detectarPasos(y, p, nArranque)
% Igual que en la app: pico local, por encima del umbral adaptativo
% max(umbralMin, kUmbral·RMS de los últimos 2 s) y a ≥ 0,3 s del anterior.
    N = numel(y); idx = []; ultimo = -Inf; sumC = 0;
    for n = 1:N
        if n > p.Nrms, sumC = sumC - y(n-p.Nrms)^2; end
        sumC = sumC + y(n)^2;
        k = n - 1; k0 = k - 1;
        if k0 >= 1 && k0 >= nArranque
            u = max(p.umbralMin, p.kUmbral*sqrt(max(sumC,0)/min(n,p.Nrms)));
            if y(k-1) < y(k) && y(k) >= y(k+1) && y(k) > u && (k-ultimo) >= p.Nref
                idx(end+1) = k; ultimo = k; %#ok<AGROW>
            end
        end
    end
end

function idx = confirmarRegularidad(cand, fs)
% Versión 2: un pico solo cuenta como paso si forma parte de una marcha
% REGULAR. Mientras no hay marcha confirmada, los candidatos se guardan en
% un buffer; cuando hay nConf seguidos cuyas ZANCADAS (2 pasos) duran lo
% mismo (±tol) se confirman todos de golpe. Se compara la zancada y no el
% paso porque al andar las dos piernas no son simétricas (con el móvil en
% el bolsillo los pasos alternan corto/largo). Una vez confirmada la marcha
% se acepta cada pico mientras no haya una pausa mayor que maxGap.
% Es causal: la app puede hacer lo mismo en tiempo real.
    nConf = 5; tol = 0.25; maxGap = round(1.5*fs);
    idx = []; buf = []; confirmado = false;
    for j = 1:numel(cand)
        k = cand(j);
        if confirmado
            if k - idx(end) <= maxGap
                idx(end+1) = k; continue;                  %#ok<AGROW>
            end
            confirmado = false; buf = k; continue;         % pausa: se reinicia
        end
        if isempty(buf), buf = k; continue; end
        if k - buf(end) > maxGap, buf = k; continue; end
        if numel(buf) >= 3
            zAnt = buf(end) - buf(end-2);                  % zancada anterior
            zNue = k - buf(end-1);                         % zancada nueva
            if abs(zNue - zAnt) > tol*zAnt
                buf = [buf(end-1) buf(end) k]; continue;   % irregular: se reinicia
            end
        end
        buf(end+1) = k;                                    %#ok<AGROW>
        if numel(buf) >= nConf
            idx = [idx buf]; buf = []; confirmado = true;  %#ok<AGROW>
        end
    end
end

function c = cadenciaAutocorr(seg, fs)
% Primer máximo local en [0,25 s, 0,75 s] con valor ≥ 0,5·máximo del rango
    kMin = round(0.25*fs); kMax = round(0.75*fs);
    r = zeros(kMax+2,1);
    for lag = 0:kMax+1
        r(lag+1) = sum(seg(1+lag:end) .* seg(1:end-lag));
    end
    c = 0;
    if r(1) <= 0, return; end
    rMax = max(r(kMin+1:kMax+1));
    if rMax/r(1) < 0.3, return; end
    for lag = kMin:kMax
        if r(lag+1) >= r(lag) && r(lag+1) >= r(lag+2) && r(lag+1) >= 0.5*rMax
            c = 60*fs/lag; return;
        end
    end
end

function c = cadenciaFFT(seg, fs, f1, f2)
    Nf = 2048;
    X = abs(fft(seg .* hamming(numel(seg)), Nf));
    f = (0:Nf-1).' * fs / Nf;
    banda = f >= f1 & f <= f2;
    fb = f(banda); [~, i] = max(X(banda));
    c = 60*fb(i);
end
