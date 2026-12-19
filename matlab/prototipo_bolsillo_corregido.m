%% =====================================================================
%  PROTOTIPO DEL PODÓMETRO (BOLSILLO) — TDA · Trabajo del 2º parcial (C1)
%
%  Cadena de procesado:
%    acelerómetro (muestreo no uniforme)
%    → remuestreo a rejilla uniforme fs = 50 Hz (interpolación lineal)
%    → módulo |a| = sqrt(x² + y² + z²)
%    → filtro paso banda 0,5–3 Hz  (FIR Hamming orden 150  vs  IIR Butterworth)
%    → detección de picos (umbral adaptativo + periodo refractario)
%    → cadencia (autocorrelación y FFT)
%
%  Uso: cambia 'archivo' y 'pasosReales' y ejecuta por secciones (Ctrl+Enter)
%  Acepta: .mat de MATLAB Mobile (timetable 'Acceleration')
%          .csv exportado por la app web (columnas t, x, y, z)
% ======================================================================
clear; close all; clc;

% Rutas relativas: ejecutar con la carpeta actual de MATLAB en matlab/ del repositorio.
carpeta     = fullfile('..', 'datos', 'MobileSensorData');
archivo     = '100_bolsillo.mat';     % <-- CAMBIA por la grabación que quieras
pasosReales = 100;                    % <-- pasos que contaste
recorte     = 1.0;  % s que se quitan al principio y al final (golpe al pulsar Empezar/Parar)

% Parámetros (los mismos que en podometro.js)
fs         = 50;       % Hz, rejilla uniforme
ordenFIR   = 150;      % → 151 coeficientes, retardo 75 muestras = 1,5 s
f1 = 0.5; f2 = 3;      % Hz, banda de paso
umbralMin  = 0.5;      % m/s²
kUmbral    = 0.6;      % umbral = max(umbralMin, kUmbral·RMS(últimos 2 s))
ventanaRMS = 2.0;      % s
refractario = 0.3;     % s
ventanaCad = 5.0;      % s

%% 1) Carga de datos
[t, ax, ay, az] = cargarDatos(fullfile(carpeta, archivo));
dentro = t >= t(1) + recorte & t <= t(end) - recorte;      % quitar los bordes
t = t(dentro); ax = ax(dentro); ay = ay(dentro); az = az(dentro);
dt = diff(t);
fprintf('Muestras: %d | Duración: %.1f s | fs media del sensor: %.1f Hz\n', ...
        numel(t), t(end)-t(1), 1/mean(dt));
fprintf('Intervalo entre muestras: media %.2f ms, desv. %.2f ms, máx %.2f ms\n', ...
        1e3*mean(dt), 1e3*std(dt), 1e3*max(dt));

figure('Name','Muestreo');
histogram(1e3*dt, 50); grid on;
xlabel('Intervalo entre muestras (ms)'); ylabel('Nº de muestras');
title('Muestreo del sensor (¿uniforme?)');

%% 2) Remuestreo a rejilla uniforme (Tema 2) y módulo
tg = (t(1) : 1/fs : t(end)).';             % rejilla uniforme
xg = interp1(t, ax, tg, 'linear');
yg = interp1(t, ay, tg, 'linear');
zg = interp1(t, az, tg, 'linear');
m  = sqrt(xg.^2 + yg.^2 + zg.^2);           % módulo: independiente de la orientación
mCrudo = sqrt(ax.^2 + ay.^2 + az.^2);

figure('Name','Señal');
plot(t - t(1), mCrudo, '.', 'MarkerSize', 6); hold on;
plot(tg - t(1), m, '-'); grid on;
xlabel('Tiempo (s)'); ylabel('|a| (m/s^2)');
legend('Muestras del sensor', sprintf('Remuestreada a %d Hz', fs));
title('Módulo de la aceleración');

%% 3) Espectro de la señal: ¿dónde está la frecuencia de los pasos?
M  = m - mean(m);                           % quitamos la gravedad (DC) solo para verlo
Nf = 2^nextpow2(8*numel(M));                % zero padding para interpolar el espectro
Xf = abs(fft(M .* hamming(numel(M)), Nf));
f  = (0:Nf-1).' * fs / Nf;
figure('Name','Espectro');
plot(f(f<=10), 20*log10(Xf(f<=10)/max(Xf))); grid on;
xline([f1 f2], '--r', {'f_1','f_2'});
xlabel('Frecuencia (Hz)'); ylabel('|X(f)| (dB)');
title('Espectro del módulo (sin DC)');

%% 4) Diseño de filtros (Tema 1)
% FIR fase lineal por ventanas (Hamming). Es la REFERENCIA del filtro de la app.
hFIR = fir1(ordenFIR, [f1 f2]/(fs/2), 'bandpass', hamming(ordenFIR+1));
% IIR Butterworth por transformación bilineal (orden 2 por banda → 4 polos)
[bIIR, aIIR] = butter(2, [f1 f2]/(fs/2), 'bandpass');

[HF, fF] = freqz(hFIR, 1, 4096, fs);
[HI, fI] = freqz(bIIR, aIIR, 4096, fs);
figure('Name','Filtros');
subplot(2,1,1);
plot(fF, 20*log10(abs(HF)), fI, 20*log10(abs(HI))); grid on; xlim([0 10]); ylim([-80 5]);
xlabel('Frecuencia (Hz)'); ylabel('|H(f)| (dB)'); legend('FIR orden 150', 'IIR Butterworth');
title('Respuesta en módulo');
subplot(2,1,2);
gdF = grpdelay(hFIR, 1, 4096, fs); gdI = grpdelay(bIIR, aIIR, 4096, fs);
plot(fF, gdF/fs, fI, gdI/fs); grid on; xlim([0 5]);
xlabel('Frecuencia (Hz)'); ylabel('Retardo de grupo (s)'); legend('FIR', 'IIR');
title('Retardo de grupo: FIR constante (fase lineal) vs IIR variable');
fprintf('Atenuación de la gravedad (0 Hz): FIR %.1f dB | IIR %.1f dB\n', ...
        20*log10(abs(sum(hFIR))), 20*log10(abs(sum(bIIR)/sum(aIIR))));

%% 5) Filtrado
yFIR = filter(hFIR, 1, m);
yIIR = filter(bIIR, aIIR, m);
retFIR = ordenFIR/2;                        % retardo FIR en muestras

%% 6) Detección de pasos (mismo algoritmo que la app)
par = struct('fs',fs,'umbralMin',umbralMin,'kUmbral',kUmbral, ...
             'Nrms',round(ventanaRMS*fs),'Nref',round(refractario*fs));
[pasFIR, umbFIR] = detectarPasos(yFIR, par, ordenFIR+1);
[pasIIR, umbIIR] = detectarPasos(yIIR, par, ordenFIR+1);   % mismo arranque para comparar

errFIR = 100*(numel(pasFIR) - pasosReales)/pasosReales;
errIIR = 100*(numel(pasIIR) - pasosReales)/pasosReales;
fprintf('\nPasos reales: %d\n', pasosReales);
fprintf('FIR: %d pasos (error %+.1f %%) | retardo %.2f s\n', numel(pasFIR), errFIR, retFIR/fs);
fprintf('IIR: %d pasos (error %+.1f %%)\n', numel(pasIIR), errIIR);

tt = tg - t(1);
figure('Name','Detección');
subplot(2,1,1);
plot(tt, yFIR); hold on; plot(tt, umbFIR, 'k--');
plot(tt(pasFIR), yFIR(pasFIR), 'rv', 'MarkerFaceColor','r'); grid on;
title(sprintf('FIR: %d pasos detectados (reales %d)', numel(pasFIR), pasosReales));
ylabel('m/s^2'); legend('Señal filtrada','Umbral','Pasos');
subplot(2,1,2);
plot(tt, yIIR); hold on; plot(tt, umbIIR, 'k--');
plot(tt(pasIIR), yIIR(pasIIR), 'rv', 'MarkerFaceColor','r'); grid on;
title(sprintf('IIR: %d pasos detectados', numel(pasIIR)));
xlabel('Tiempo (s)'); ylabel('m/s^2');

%% 7) Cadencia: autocorrelación vs FFT (sobre la señal FIR)
W  = round(ventanaCad*fs);
kk = (ordenFIR+1+W) : fs : numel(yFIR);     % una estimación por segundo
cadAC = zeros(size(kk)); cadFFT = zeros(size(kk));
for i = 1:numel(kk)
    seg = yFIR(kk(i)-W+1 : kk(i));
    cadAC(i)  = cadenciaAutocorr(seg, fs);
    cadFFT(i) = cadenciaFFT(seg, fs, f1, f2);
end
cadReal = NaN;
if numel(pasFIR) > 2, cadReal = 60*fs*(numel(pasFIR)-1)/(pasFIR(end)-pasFIR(1)); end  % media
figure('Name','Cadencia');
plot(tt(kk), cadAC, 'o-', tt(kk), cadFFT, 's-'); grid on;
if ~isnan(cadReal), yline(cadReal, '--k', 'Cadencia media (pasos detectados)'); end
xlabel('Tiempo (s)'); ylabel('Pasos/min'); legend('Autocorrelación','FFT');
title('Estimación de la cadencia');

%% ====================== FUNCIONES LOCALES ============================
function [t, x, y, z] = cargarDatos(archivo)
    [~,~,ext] = fileparts(archivo);
    if strcmpi(ext, '.mat')
        S = load(archivo);
        A = S.Acceleration;                         % timetable de MATLAB Mobile
        t = seconds(A.Timestamp - A.Timestamp(1));
        x = A.X; y = A.Y; z = A.Z;
    else
        D = readmatrix(archivo);                    % CSV de la app: t, x, y, z
        t = D(:,1) - D(1,1); x = D(:,2); y = D(:,3); z = D(:,4);
    end
    [t, iu] = unique(t);                            % por si hay instantes repetidos
    x = x(iu); y = y(iu); z = z(iu);
end

function [idx, umbral] = detectarPasos(y, p, nArranque)
% Réplica exacta de la app: pico local en k = n−1, por encima de
% max(umbralMin, kUmbral·RMS de los últimos Nrms valores hasta n),
% y separado al menos Nref muestras del paso anterior.
% (Índices "0-based" como en JavaScript: k0 = k−1)
    N = numel(y); idx = []; umbral = p.umbralMin*ones(N,1);
    ultimo = -Inf; sumC = 0;
    for n = 1:N
        if n > p.Nrms, sumC = sumC - y(n-p.Nrms)^2; end
        sumC = sumC + y(n)^2;
        k = n - 1;                                  % muestra candidata
        k0 = k - 1;                                 % su índice "0-based"
        if k0 >= 1 && k0 >= nArranque
            rms = sqrt(max(sumC,0) / min(n, p.Nrms));
            u = max(p.umbralMin, p.kUmbral*rms); umbral(k) = u;
            if y(k-1) < y(k) && y(k) >= y(k+1) && y(k) > u && (k - ultimo) >= p.Nref
                idx(end+1) = k; ultimo = k; %#ok<AGROW>
            end
        end
    end
end

function c = cadenciaAutocorr(seg, fs)
% Primer máximo local en [0,25 s, 0,75 s] con valor ≥ 0,5·máximo del rango.
% El rango acaba en 0,75 s (80 pasos/min) para no confundir el PASO con la
% ZANCADA (2 pasos), que es un "error de octava" como en la detección de tono.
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
% Pico del espectro en la banda de paso (con zero padding)
    Nf = 2048;
    X = abs(fft(seg .* hamming(numel(seg)), Nf));
    f = (0:Nf-1).' * fs / Nf;
    banda = f >= f1 & f <= f2;
    fb = f(banda); [~, i] = max(X(banda));
    c = 60*fb(i);
end
