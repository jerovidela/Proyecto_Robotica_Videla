clear; clc; close all;
run('modelo_robot.m');
% Matriz homogenea de Denavit-Hartenberg estandar
A = @(theta, d, a, alpha) [cos(theta) -sin(theta)*cos(alpha)  sin(theta)*sin(alpha) a*cos(theta);
                           sin(theta)  cos(theta)*cos(alpha) -cos(theta)*sin(alpha) a*sin(theta);
                           0           sin(alpha)             cos(alpha)            d;
                           0           0                      0                     1];

rng(1);             % misma secuencia al azar en cada corrida
N = 100;            % configuraciones de prueba
qmin = R.qlim(:,1)';
qmax = R.qlim(:,2)';
error_max = 0;

for k = 1:N
    q = qmin + rand(1,7).*(qmax - qmin);

    T = R.base.T;
    for i = 1:7
        theta = dh(i,1);
        d = dh(i,2);
        a = dh(i,3);
        alpha = dh(i,4);
        if dh(i,5) == 1                     % prismatica (riel): varia d
            d = q(i);
        else                                % rotacional: varia theta
            theta = q(i) + R.links(i).offset;
        end
        T = T * A(theta, d, a, alpha);
    end
    T = T * R.tool.T;

    T_toolbox = R.fkine(q).T;
    error_max = max(error_max, norm(T - T_toolbox));
end
fprintf('1) Producto DH vs fkine (%d configuraciones)\n', N);
fprintf('   Error maximo: %.2e (%.1f veces eps)\n', error_max, error_max/eps);
if error_max < tol
    fprintf('   Menor que la tolerancia (%.1e): las dos matrices coinciden\n\n', tol);
else
    fprintf('   ATENCION: supera la tolerancia (%.1e)\n\n', tol);
end

% Posturas conocidas, medidas en el centro de muñeca
q_home = [0 0 -pi/2 pi/2 0 0 0];             % HOME: A2 = -90, A3 = 90
T = R.base * R.A(1:6, q_home);
fprintf('2) HOME [0 -90 90 0 0 0], centro de muñeca\n');
fprintf('   Modelo:    x = %.3f  z = %.3f m\n', T.t(1), T.t(3));
fprintf('   Geometria: x = a1 + d4 = %.3f  z = h_riel + d1 + a2 + a3 = %.3f m\n\n', a1 + d4, h_riel + d1 + a2 + a3);

A3_estirado = pi/2 - atan2(d4, a3);
q_estirado = [0 0 0 A3_estirado 0 0 0];
T = R.base * R.A(1:6, q_estirado);
alcance = sqrt(T.t(1)^2 + T.t(2)^2);
fprintf('3) Brazo estirado (A2 = 0, A3 = %.1f grados)\n', rad2deg(A3_estirado));
fprintf('   Alcance del modelo: %.0f mm   (hoja de datos: 3904 mm)\n', alcance*1000);

figure('Name', 'HOME');
R_dibujo.plot(q_home, 'workspace', [-1.5 4 -1.5 3.5 -0.2 4], opciones_plot{:});
title('KUKA KR 120 R3900-2 K sobre riel: posición HOME');

% Marcos DH en HOME con el riel en 1 m: {0} es la base, {i} el marco del eslabon i y T el TCP
q_dh = [1 q_home(2:7)];
o = R.base.t;
for i = 1:7
    Ti = R.base * R.A(1:i, q_dh);
    o(:, i+1) = Ti.t;
end
T = R.fkine(q_dh);
o(:, 9) = T.t;
figure('Name', 'Marcos DH');
plot3(o(1,:), o(2,:), o(3,:), 'LineWidth', 2);   % eslabones
hold on;
trplot(R.base.T, 'frame', '0', 'length', 0.35);
for i = 1:7
    Ti = R.base * R.A(1:i, q_dh);
    trplot(Ti.T, 'frame', num2str(i), 'length', 0.35);
end
trplot(T.T, 'frame', 'T', 'length', 0.35);
axis equal; grid on; view(-30, 20);
axis([-0.5 3.8 -0.5 1.5 0 4]);
xlabel('X [m]'); ylabel('Y [m]'); zlabel('Z [m]');
title('Marcos de Denavit-Hartenberg en HOME');
