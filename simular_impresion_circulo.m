if ~exist('trayectoria.mat', 'file'), run('generar_trayectoria_circulo.m'); end
if ~exist('animar', 'var'), animar = true; end
clc; close all;
clearvars -except animar
run('modelo_robot.m');

load('trayectoria.mat');

N = numel(t);
nombres = {'Riel', 'A1', 'A2', 'A3', 'A4', 'A5', 'A6'};
unidad  = {'m', '°', '°', '°', '°', '°', '°'};
f_u = [1 180/pi*ones(1,6)];                        % factor de unidades por eje
t_imp = t([find(imprimiendo, 1), find(imprimiendo, 1, 'last')]);   % inicio y fin de la impresion

% Cinematica directa de la solucion: TCP, direccion de la boquilla y velocidad por jacobiano
P_cd = zeros(N, 3);
V_j = zeros(N, 3);
err_dir = zeros(N, 1);
for i = 1:N
    T = R.fkine(Q(i,:));
    T = T.T;
    P_cd(i,:) = T(1:3,4)';%'
    err_dir(i) = norm(T(1:3,3) + n);              % la boquilla debe apuntar a -n
    J = R.jacob0(Q(i,:));
    V_j(i,:) = (J(1:3,:) * Qd(i,:)')';%'
end
err_pos = sqrt(sum((P_cd(imprimiendo,:) - P_c).^2, 2));
err_dir = err_dir(imprimiendo);
v_j = sqrt(sum(V_j.^2, 2));

fprintf('Simulacion: %d muestras, %.0f s en total\n', N, t(end));
fprintf('1) Error de la solucion CD(q) vs el circulo pedido\n');
fprintf('   Posicion:  %.2e m (%.1f veces eps)\n', max(err_pos), max(err_pos)/eps);
fprintf('   Direccion: %.2e (%.1f veces eps)\n', max(err_dir), max(err_dir)/eps);
if max(err_pos) < tol && max(err_dir) < tol
    fprintf('   Menores que la tolerancia (%.1e): la solucion reproduce el circulo\n', tol);
else
    fprintf('   ATENCION: superan la tolerancia (%.1e)\n', tol);
end
fprintf('2) |v_TCP| = |J*dq/dt| maxima mientras imprime: %.4f m/s (consigna %.2f)\n', ...
        max(v_j(imprimiendo)), v_imp);

if animar
    salto = max(1, ceil(N / 600));                 % unos 600 cuadros
    figure('Name', 'Animacion');
    R_dibujo.plot(Q(1,:), 'workspace', [-0.5 4.5 -0.5 max(Q(:,1))+1 0 4], opciones_plot{:});
    hold on;
    plot3(P_c(:,1), P_c(:,2), P_c(:,3));
    estela = plot3(nan, nan, nan, 'LineWidth', 2);            % cordon depositado
    title('Impresión de una capa circular');
    for i = 1:salto:N
        R_dibujo.animate(Q(i,:));
        hecho = imprimiendo & (1:N)' <= i;
        set(estela, 'XData', P_cd(hecho,1), 'YData', P_cd(hecho,2), 'ZData', P_cd(hecho,3));
        drawnow;
    end
end

% Posiciones, velocidades y aceleraciones articulares
figure('Name', 'Posiciones');
for j = 1:7
    subplot(4, 2, j);
    plot(t, Q(:,j)*f_u(j), 'LineWidth', 1.2);
    xline(t_imp, '--');
    grid on; ylabel([nombres{j} ' [' unidad{j} ']']);
    if j >= 6, xlabel('Tiempo [s]'); end
end
sgtitle('Posiciones articulares', 'FontSize', 11);

figure('Name', 'Velocidades');
for j = 1:7
    subplot(4, 2, j);
    plot(t, Qd(:,j)*f_u(j), 'LineWidth', 1.2);
    xline(t_imp, '--');
    grid on; ylabel([nombres{j} ' [' unidad{j} '/s]']);
    if j >= 6, xlabel('Tiempo [s]'); end
end
sgtitle('Velocidades articulares', 'FontSize', 11);

figure('Name', 'Aceleraciones');
for j = 1:7
    subplot(4, 2, j);
    plot(t, Qdd(:,j)*f_u(j), 'LineWidth', 1.2);
    xline(t_imp, '--');
    grid on; ylabel([nombres{j} ' [' unidad{j} '/s^2]']);
    if j >= 6, xlabel('Tiempo [s]'); end
end
sgtitle('Aceleraciones articulares', 'FontSize', 11);

% Posicion del TCP en el tiempo, para leer las curvas articulares sobre la trayectoria
figure('Name', 'Posicion del TCP');
ejes = {'X', 'Y', 'Z'};
for j = 1:3
    subplot(3, 1, j);
    plot(t, P(:,j), 'LineWidth', 1.2);
    xline(t_imp, '--');
    grid on; ylabel([ejes{j} ' [m]']);
end
xlabel('Tiempo [s]');
sgtitle('Posición del TCP', 'FontSize', 11);

% Riel: posicion y velocidad
figure('Name', 'Riel');
subplot(2, 1, 1);
plot(t, P(:,2)); hold on;
plot(t, Q(:,1), 'LineWidth', 1.5);
grid on; ylabel('Y [m]');
xline(t_imp, '--');
legend('Y del TCP', 'Riel', 'Location', 'northeast');
title(sprintf('Riel: promedio de la Y de la boquilla en las próximas %d muestras', N_ventana));
subplot(2, 1, 2);
plot(t, Qd(:,1), 'LineWidth', 1.2);
xline(t_imp, '--');
grid on; xlabel('Tiempo [s]'); ylabel('Velocidad del riel [m/s]');

% Velocidad del TCP
figure('Name', 'Velocidad del TCP');
plot(t, v_j, 'LineWidth', 1.5);
xline(t_imp, '--');
grid on; xlabel('Tiempo [s]'); ylabel('|J·dq/dt| [m/s]');
title('Velocidad del TCP: ida, impresión a 0,15 m/s y vuelta');

% Giro libre alrededor de la boquilla: w en el primer punto y psi durante la impresion
figure('Name', 'Giro psi');
subplot(1, 2, 1);
plot(rad2deg(ps0), w0, 'LineWidth', 1.2); hold on;
plot(rad2deg(mod(psi(1), 2*pi)), max(w0), 'o', 'MarkerSize', 7, 'LineWidth', 1.5);
grid on; xlim([0 360]); xlabel('\psi [°]'); ylabel('w = |det J_{brazo}| [m^3]');
title('Primer punto: w según \psi');
subplot(1, 2, 2);
plot(t(imprimiendo), rad2deg(psi), 'LineWidth', 1.2);
grid on; xlabel('Tiempo [s]'); ylabel('\psi [°]');
title('\psi mientras imprime');
