%% exportar_csv.m — Guarda cada grabación de MATLAB Mobile (.mat) también en CSV
%  (t en segundos desde el inicio, x, y, z en m/s²) para hacer las figuras
%  de la memoria y para entregarlas junto al código.
% Rutas relativas: ejecutar con la carpeta actual de MATLAB en matlab/ del repositorio.
carpeta = fullfile('..', 'datos', 'MobileSensorData');
f = dir(fullfile(carpeta, '*.mat'));
for i = 1:numel(f)
    S = load(fullfile(carpeta, f(i).name));
    if ~isfield(S, 'Acceleration'), continue; end
    A = S.Acceleration;
    t = seconds(A.Timestamp - A.Timestamp(1));
    T = table(t, A.X, A.Y, A.Z, 'VariableNames', {'t','x','y','z'});
    [~, nm] = fileparts(f(i).name);
    writetable(T, fullfile(carpeta, [strrep(nm, ' ', '_') '.csv']));
    fprintf('%-30s -> %d muestras\n', f(i).name, height(T));
end
