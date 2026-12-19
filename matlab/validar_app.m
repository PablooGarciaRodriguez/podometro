%% =====================================================================
%  VALIDACIÓN DE LA APP FRENTE A MATLAB
%  Usa los dos CSV que descarga la app (crudo_*.csv y procesado_*.csv):
%   1) Pasa el CSV crudo por la cadena de MATLAB (interp1 + fir1 + filter)
%   2) Compara la señal filtrada y los pasos con lo que calculó la app
% ======================================================================
clear; close all; clc;

% Rutas relativas: ejecutar con la carpeta actual de MATLAB en matlab/ del repositorio.
% Cambia los nombres por los de otra prueba de datos/app/ para validarla.
archivoCrudo     = fullfile('..', 'datos', 'app', 'crudo_2026-12-17-12-04-34.csv');
archivoProcesado = fullfile('..', 'datos', 'app', 'procesado_2026-12-17-12-04-34.csv');

fs = 50; ordenFIR = 150; f1 = 0.5; f2 = 3;
par = struct('fs',fs,'umbralMin',1.5,'kUmbral',0.6,'Nrms',round(2*fs),'Nref',round(0.3*fs));

% --- MATLAB (referencia) ---
D = readmatrix(archivoCrudo);                 % t, x, y, z
t = D(:,1);
tg = (t(1) : 1/fs : t(end)).';
m  = sqrt(interp1(t,D(:,2),tg).^2 + interp1(t,D(:,3),tg).^2 + interp1(t,D(:,4),tg).^2);
h  = fir1(ordenFIR, [f1 f2]/(fs/2), 'bandpass', hamming(ordenFIR+1));
yM = filter(h, 1, m);
pasosM = detectarPasos(yM, par, ordenFIR+1);
pasosMv2 = confirmarRegularidad(pasosM, fs);

% --- App (JavaScript) ---
P = readmatrix(archivoProcesado);             % n, t, y, paso, paso_v2
yA = P(:,3);
pasosA = find(P(:,4) == 1).';
pasosAv2 = find(P(:,5) == 1).';

% --- Comparación ---
N = min(numel(yM), numel(yA));
err = yM(1:N) - yA(1:N);
fprintf('Muestras comparadas: %d\n', N);
fprintf('Error máximo |y_MATLAB − y_app| = %.3e m/s^2\n', max(abs(err)));
fprintf('SNR de la implementación = %.1f dB\n', 10*log10(sum(yM(1:N).^2)/sum(err.^2)));
fprintf('Pasos v1: MATLAB %d | app %d | coincidentes %d\n', ...
        numel(pasosM), numel(pasosA), numel(intersect(pasosM, pasosA)));
fprintf('Pasos v2: MATLAB %d | app %d | coincidentes %d\n', ...
        numel(pasosMv2), numel(pasosAv2), numel(intersect(pasosMv2, pasosAv2)));

tt = (0:N-1).'/fs;
figure('Name','Validación');
subplot(2,1,1);
plot(tt, yM(1:N), tt, yA(1:N), '--'); grid on;
legend('MATLAB (fir1 + filter)', 'App (JavaScript)');
ylabel('m/s^2'); title('Señal filtrada');
subplot(2,1,2);
plot(tt, err); grid on; xlabel('Tiempo (s)'); ylabel('Error (m/s^2)');
title('Diferencia MATLAB − app');

function idx = confirmarRegularidad(cand, fs)
% Misma regla que la app (configuración elegida con barrido_regularidad.m):
% confirmar con 5 picos de zancada regular (±15 %); con la marcha ya
% confirmada se acepta cada pico mientras no haya una pausa > 1,5 s.
    nConf = 5; tol = 0.15; tolC = Inf; maxGap = round(1.5*fs);
    idx = []; buf = []; conf = false;
    for k = cand(:).'
        if conf
            if k - idx(end) > maxGap, conf = false; buf = k; continue; end
            if numel(idx) >= 3 && isfinite(tolC)
                zA = idx(end) - idx(end-2); zN = k - idx(end-1);
                if abs(zN - zA) > tolC*zA, conf = false; buf = [idx(end-1) idx(end) k]; continue; end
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
        if numel(buf) >= nConf, idx = [idx setdiff(buf, idx)]; buf = []; conf = true; end %#ok<AGROW>
    end
end

function idx = detectarPasos(y, p, nArranque)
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
