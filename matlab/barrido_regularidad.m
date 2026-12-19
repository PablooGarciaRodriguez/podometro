%% =====================================================================
%  BARRIDO DE PARÁMETROS DEL DETECTOR — TDA · Podómetro (C1)
%
%  Objetivo: elegir con datos (no "a ojo") la configuración del detector
%  que mejor equilibra:
%     - acertar los pasos al ANDAR/CORRER  (error total en pasos)
%     - no contar pasos cuando NO se anda  (falsos positivos)
%
%  Se prueban todas las combinaciones de:
%     umbralMin : umbral mínimo de amplitud tras el filtro (m/s²)
%     tol       : tolerancia de la zancada para CONFIRMAR la marcha
%     tolC      : tolerancia de la zancada YA confirmada (Inf = no se comprueba,
%                 que es la versión 2 actual)
%     nConf     : nº de picos seguidos necesarios para confirmar
%
%  Grabaciones: las 7 de MATLAB Mobile (100 Hz) + 4 de la app (60 Hz).
% ======================================================================
clear; close all; clc;

% Rutas relativas: ejecutar con la carpeta actual de MATLAB en matlab/ del repositorio.
base = fullfile('..', 'datos');
mm   = fullfile(base, 'MobileSensorData');
res  = fullfile('..', 'resultados');

% {archivo, pasos reales, tipo}   tipo: 'mat' (MATLAB Mobile) o 'csv' (app)
G = {
  fullfile(mm,'mano_100.mat'),                 100, 'mat'
  fullfile(mm,'100_bolsillo.mat'),             100, 'mat'
  fullfile(mm,'lento_30seg.mat'),               48, 'mat'
  fullfile(mm,'rapido_30seg.mat'),              65, 'mat'
  fullfile(mm,'correr_57pasos_20seg.mat'),      57, 'mat'
  fullfile(mm,'quieto_20seg.mat'),               0, 'mat'
  fullfile(mm,'falsos_20seg.mat'),               0, 'mat'
  fullfile(base,'app','crudo_2026-12-16-19-02-56.csv'), 100, 'csv'   % app, mano
  fullfile(base,'app','crudo_2026-12-16-19-07-57.csv'), 100, 'csv'   % app, bolsillo
  fullfile(base,'app','crudo_2026-12-16-19-10-39.csv'),   0, 'csv'   % app, falsos
  fullfile(base,'app','crudo_2026-12-16-19-13-32.csv'),  30, 'csv'   % app, vídeo
};
fs = 50; ordenFIR = 150; f1 = 0.5; f2 = 3; recorte = 1.0;
h = fir1(ordenFIR, [f1 f2]/(fs/2), 'bandpass', hamming(ordenFIR+1));

% --- Señal filtrada de cada grabación (se calcula una sola vez) -------
nG = size(G,1); Y = cell(nG,1); reales = [G{:,2}].';
nombres = strings(nG,1);
for i = 1:nG
    [t, x, y, z] = cargar(G{i,1}, G{i,3}, recorte);
    tg = (t(1) : 1/fs : t(end)).';
    m  = sqrt(interp1(t,x,tg).^2 + interp1(t,y,tg).^2 + interp1(t,z,tg).^2);
    Y{i} = filter(h, 1, m);
    [~, nm] = fileparts(G{i,1}); nombres(i) = string(nm);
end
andar = reales > 0;

% --- Barrido --------------------------------------------------------
umbrales = [0.5 1.0 1.5];
tols     = [0.15 0.20 0.25];
tolCs    = [Inf 0.5 0.4 0.3];
nConfs   = [5 6];

filas = [];
for u = umbrales
    cand = cell(nG,1);
    for i = 1:nG, cand{i} = detectarPasos(Y{i}, fs, u, ordenFIR+1); end
    v1 = cellfun(@numel, cand);
    filas = [filas; u, NaN, NaN, NaN, sum(abs(v1(andar)-reales(andar))), sum(v1(~andar)), v1.']; %#ok<AGROW>
    for tl = tols
        for tc = tolCs
            for nc = nConfs
                d = zeros(nG,1);
                for i = 1:nG, d(i) = numel(confirmar(cand{i}, fs, tl, tc, nc)); end
                filas = [filas; u, tl, tc, nc, sum(abs(d(andar)-reales(andar))), sum(d(~andar)), d.']; %#ok<AGROW>
            end
        end
    end
end

T = array2table(filas(:,1:6), 'VariableNames', ...
    {'umbralMin','tol','tolC','nConf','ErrorAndar','Falsos'});
T.Total = T.ErrorAndar + T.Falsos;
T.Version = repmat("v2", height(T), 1);  T.Version(isnan(T.tol)) = "v1 (sin regularidad)";

fprintf('Pasos reales al andar/correr: %d en %d grabaciones | grabaciones sin andar: %d\n\n', ...
        sum(reales(andar)), sum(andar), sum(~andar));

fprintf('=== Referencias ===\n');
ref = T(T.umbralMin==0.5 & (isnan(T.tol) | (T.tol==0.25 & isinf(T.tolC) & T.nConf==5)), :);
disp(ref);

fprintf('=== Las 10 mejores configuraciones (menor error total) ===\n');
[~, ord] = sortrows([T.Total T.Falsos T.ErrorAndar]);
disp(T(ord(1:10), :));

% Detalle por grabación de la mejor
best = ord(1);
fprintf('=== Detalle de la mejor (umbralMin=%.1f, tol=%.2f, tolC=%g, nConf=%d) ===\n', ...
        T.umbralMin(best), T.tol(best), T.tolC(best), T.nConf(best));
D = table(nombres, reales, filas(best,7:end).', 'VariableNames', {'Grabacion','Reales','Detectados'});
disp(D);

writetable(T(ord,:), fullfile(res, 'tabla4_barrido.csv'));
fprintf('Tabla completa guardada en tabla4_barrido.csv\n');

% Gráfica: compromiso error al andar vs falsos positivos
figure('Name','Compromiso');
es2 = T.Version == "v2";
scatter(T.Falsos(es2), T.ErrorAndar(es2), 40, T.umbralMin(es2), 'filled'); hold on;
scatter(T.Falsos(~es2), T.ErrorAndar(~es2), 90, 'kx', 'LineWidth', 2);
scatter(T.Falsos(best), T.ErrorAndar(best), 160, 'ro', 'LineWidth', 2);
cb = colorbar; cb.Label.String = 'umbralMin (m/s^2)';
grid on; xlabel('Pasos falsos (grabaciones sin andar)');
ylabel('Error al andar (pasos)');
legend('v2 (cada configuración)', 'v1 sin regularidad', 'Elegida', 'Location', 'best');
title('Compromiso del detector: aciertos al andar frente a falsos positivos');

%% ====================== FUNCIONES LOCALES ============================
function [t, x, y, z] = cargar(archivo, tipo, recorte)
    if strcmp(tipo, 'mat')
        S = load(archivo); A = S.Acceleration;
        t = seconds(A.Timestamp - A.Timestamp(1)); x = A.X; y = A.Y; z = A.Z;
    else
        D = readmatrix(archivo);
        t = D(:,1) - D(1,1); x = D(:,2); y = D(:,3); z = D(:,4);
    end
    [t, iu] = unique(t); x = x(iu); y = y(iu); z = z(iu);
    dentro = t >= t(1) + recorte & t <= t(end) - recorte;
    t = t(dentro); x = x(dentro); y = y(dentro); z = z(dentro);
end

function idx = detectarPasos(y, fs, umbralMin, nArranque)
    Nrms = round(2*fs); Nref = round(0.3*fs); kU = 0.6;
    N = numel(y); idx = []; ultimo = -Inf; sumC = 0;
    for n = 1:N
        if n > Nrms, sumC = sumC - y(n-Nrms)^2; end
        sumC = sumC + y(n)^2;
        k = n - 1; k0 = k - 1;
        if k0 >= 1 && k0 >= nArranque
            u = max(umbralMin, kU*sqrt(max(sumC,0)/min(n,Nrms)));
            if y(k-1) < y(k) && y(k) >= y(k+1) && y(k) > u && (k-ultimo) >= Nref
                idx(end+1) = k; ultimo = k; %#ok<AGROW>
            end
        end
    end
end

function idx = confirmar(cand, fs, tol, tolC, nConf)
% Regularidad de la ZANCADA. tolC = Inf reproduce la versión 2 actual
% (una vez confirmada la marcha no se vuelve a comprobar).
    maxGap = round(1.5*fs); idx = []; buf = []; conf = false;
    for k = cand(:).'
        if conf
            if k - idx(end) > maxGap, conf = false; buf = k; continue; end
            if numel(idx) >= 3 && isfinite(tolC)
                zA = idx(end) - idx(end-2); zN = k - idx(end-1);
                if abs(zN - zA) > tolC*zA
                    conf = false; buf = [idx(end-1) idx(end) k]; continue;
                end
            end
            idx(end+1) = k; continue; %#ok<AGROW>
        end
        if isempty(buf), buf = k; continue; end
        if k - buf(end) > maxGap, buf = k; continue; end
        if numel(buf) >= 3
            zA = buf(end) - buf(end-2); zN = k - buf(end-1);
            if abs(zN - zA) > tol*zA, buf = [buf(end-1) buf(end) k]; continue; end
        end
        buf(end+1) = k; %#ok<AGROW>
        if numel(buf) >= nConf
            idx = [idx setdiff(buf, idx)]; buf = []; conf = true; %#ok<AGROW>
        end
    end
end
