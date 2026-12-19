%% ver_grabaciones.m — Muestra todas las grabaciones de una vez
clear; close all; clc;

% Rutas relativas: ejecutar con la carpeta actual de MATLAB en matlab/ del repositorio.
carpeta = fullfile('..', 'datos', 'MobileSensorData');

archivos = {'mano_100.mat', '100_bolsillo.mat', 'lento_30seg.mat', ...
    'rapido_30seg.mat', 'correr_57pasos_20seg.mat', ...
    'quieto_20seg.mat', 'falsos_20seg.mat'};
pasosReales = [100 100 48 65 57 0 0];

figure('Name', 'Señales');
for i = 1:numel(archivos)
    S = load(fullfile(carpeta, archivos{i}));
    A = S.Acceleration;
    t = seconds(A.Timestamp - A.Timestamp(1));
    a = sqrt(A.X.^2 + A.Y.^2 + A.Z.^2);

    subplot(4, 2, i)
    plot(t, a), grid on
    title(sprintf('%s (%d pasos)', archivos{i}, pasosReales(i)), 'Interpreter', 'none')
    xlabel('t (s)'), ylabel('|a| (m/s^2)')

    fprintf('%-28s %6d muestras   fs media = %6.1f Hz\n', ...
        archivos{i}, numel(t), 1/mean(diff(t)));
end

% Muestreo de la grabación base
S = load(fullfile(carpeta, 'mano_100.mat'));
t = seconds(S.Acceleration.Timestamp - S.Acceleration.Timestamp(1));
figure('Name', 'Muestreo');
histogram(diff(t)*1000), grid on
xlabel('Intervalo entre muestras (ms)'), title('mano\_100: muestreo')