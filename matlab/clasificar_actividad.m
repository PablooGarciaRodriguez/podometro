%% =====================================================================
%  AMPLIACIÓN: ANDAR / CORRER Y DISTANCIA — TDA · Podómetro (C1)
%
%  Misma regla que la app (podometro.js):
%    - cadencia de los últimos 4 intervalos entre pasos confirmados
%    - si cadencia ≥ 140 pasos/min → CORRIENDO, si no → ANDANDO
%    - distancia = Σ longitud de paso, con longitud ≈ 0,415·h andando
%      y ≈ 0,60·h corriendo (h = altura)
%  Se comprueba con las grabaciones de MATLAB Mobile, cuya actividad real
%  se conoce (lento, rápido y mano/bolsillo = andar; correr = correr).
% ======================================================================
clear; close all; clc;

% Rutas relativas: ejecutar con la carpeta actual de MATLAB en matlab/ del repositorio.
mm = fullfile('..', 'datos', 'MobileSensorData');
G = {  % archivo, actividad real, pasos reales
  'lento_30seg.mat',          'andar',  48
  'mano_100.mat',             'andar', 100
  '100_bolsillo.mat',         'andar', 100
  'rapido_30seg.mat',         'andar',  65
  'correr_57pasos_20seg.mat', 'correr', 57
};
altura = 1.75;                     % m  <-- pon tu altura
cadCorrer = 140; kAndar = 0.415; kCorrer = 0.60;
fs = 50; ordenFIR = 150; recorte = 1.0;
h = fir1(ordenFIR, [0.5 3]/(fs/2), 'bandpass', hamming(ordenFIR+1));

nG = size(G,1);
res = table('Size',[nG 7], 'VariableTypes', {'string','string','double','double','double','double','double'}, ...
    'VariableNames', {'Grabacion','Real','PasosReales','Pasos','CadMedia','PctCorriendo','Distancia_m'});
figure('Name','Cadencia por paso'); hold on; grid on;
for i = 1:nG
    S = load(fullfile(mm, G{i,1})); A = S.Acceleration;
    t = seconds(A.Timestamp - A.Timestamp(1));
    [t, iu] = unique(t); x = A.X(iu); y = A.Y(iu); z = A.Z(iu);
    d = t >= t(1)+recorte & t <= t(end)-recorte; t = t(d); x = x(d); y = y(d); z = z(d);
    tg = (t(1):1/fs:t(end)).';
    m = sqrt(interp1(t,x,tg).^2 + interp1(t,y,tg).^2 + interp1(t,z,tg).^2);
    yf = filter(h, 1, m);
    p = confirmar(detectarPasos(yf, fs, 1.5, ordenFIR+1), fs);

    % Cadencia de los últimos 4 intervalos en cada paso (como la app)
    cad = zeros(size(p)); corr = false(size(p)); dist = 0; maxGap = round(1.5*fs);
    for j = 1:numel(p)
        s = 0; n = 0;
        for q = j:-1:2
            dd = p(q) - p(q-1);
            if dd > maxGap || n == 4, break; end
            s = s + dd; n = n + 1;
        end
        if n > 0, cad(j) = 60*fs*n/s; elseif j > 1, cad(j) = cad(j-1); end
        corr(j) = cad(j) >= cadCorrer;
        dist = dist + altura*(corr(j)*kCorrer + ~corr(j)*kAndar);
    end
    res(i,:) = {G{i,1}, G{i,2}, G{i,3}, numel(p), mean(cad(2:end)), 100*mean(corr), dist};
    plot((p(2:end)-1)/fs, cad(2:end), '.-', 'DisplayName', G{i,1});
end
yline(cadCorrer, 'k--', 'Umbral andar/correr (140)', 'LineWidth', 1.5, 'HandleVisibility', 'off');
xlabel('Tiempo (s)'); ylabel('Cadencia (pasos/min)');
title('Cadencia paso a paso y umbral de clasificación');
legend('Interpreter', 'none', 'Location', 'best');

disp(res);
writetable(res, fullfile('..', 'resultados', 'tabla5_actividad.csv'));

%% ====================== FUNCIONES LOCALES ============================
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

function idx = confirmar(cand, fs)
% Configuración final: 5 picos con zancada regular (±15 %) para confirmar;
% con la marcha confirmada se acepta cada pico salvo pausa > 1,5 s.
    nConf = 5; tol = 0.15; maxGap = round(1.5*fs);
    idx = []; buf = []; conf = false;
    for k = cand(:).'
        if conf
            if k - idx(end) > maxGap, conf = false; buf = k; continue; end
            idx(end+1) = k; continue; %#ok<AGROW>
        end
        if isempty(buf), buf = k; continue; end
        if k - buf(end) > maxGap, buf = k; continue; end
        if numel(buf) >= 3
            zA = buf(end) - buf(end-2); zN = k - buf(end-1);
            if abs(zN - zA) > tol*zA, buf = [buf(end-1) buf(end) k]; continue; end
        end
        buf(end+1) = k; %#ok<AGROW>
        if numel(buf) >= nConf, idx = [idx setdiff(buf, idx)]; buf = []; conf = true; end %#ok<AGROW>
    end
end
