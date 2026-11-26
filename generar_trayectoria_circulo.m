clearvars -except animar      % animar es la opcion de simular_impresion_circulo, que puede llamar a este script
clc; close all;
run('modelo_robot.m');

% Una capa circular sobre la cama, con la boquilla vertical hacia abajo
x_c = 3.1;                  % centro del circulo [m]
y_c = 4.2;
r = 0.8;                    % radio [m]: el mayor que deja al brazo lejos de topes y singularidades
v_imp = 0.15;               % velocidad de impresion [m/s]
t_rampa = 2;                % duracion de la rampa de arranque y de parada [s]
dt = 0.02;
n = [0; 0; 1];              % la boquilla apunta a -n (hacia abajo)
q_home = [0 0 -pi/2 pi/2 0 0 0];     % HOME con el carro al inicio del riel
T_ida = 10;                 % tiempo para ir de HOME al circulo y para volver [s]
T_baja = 2;                 % de ese tiempo, lo que tarda en bajar al circulo y en subir al terminar [s]
h_aprox = 0.05;             % altura de aproximacion y de retiro sobre la cama [m]
N_ventana = 800;            % muestras hacia adelante que promedia el riel (16 s)

% Circulo: lspb sobre el angulo th. La distancia recorrida es r*th, asi que la
% boquilla va a v_imp en la meseta. Con tf = L/v_imp + t_rampa, cada rampa dura t_rampa
L = 2*pi*r;
tf = ceil((L/v_imp + t_rampa)/dt) * dt;
t_c = (0:dt:tf)';%'
th = lspb(-pi/2, 3*pi/2, t_c, v_imp/r);
P_c = [x_c + r*cos(th), y_c + r*sin(th), z_cama*ones(size(th))];
N = numel(t_c);

% Riel: promedio de la Y de la boquilla en las proximas N_ventana muestras. El carro no sigue
% cada ida y vuelta de la boquilla sino su promedio, y el brazo absorbe el resto. Al final la
% ventana se completa repitiendo el ultimo punto, asi el carro frena de a poco
y_ext = [P_c(:,2); P_c(end,2)*ones(N_ventana-1, 1)];
y_ventana = movmean(y_ext, [0 N_ventana-1]);
Qriel = y_ventana(1:N);

% Cinematica inversa punto a punto. El giro psi de la boquilla es libre: en cada punto se usa
% el que maximiza la manipulabilidad del brazo, w = |det J|, buscado con fminbnd a +-3 grados
% del psi anterior. Asi se sigue siempre el mismo maximo y psi varia en forma continua.

% Primer punto: w para cada giro, de a 1 grado; se arranca en el maximo
ps0 = deg2rad(0:359);
w0 = zeros(size(ps0));
for k = 1:numel(ps0)
    [~, ~, info] = cinematica_inversa_impresion(R, P_c(1,:)', n, Qriel(1), [], ps0(k));%'
    w0(k) = info.w;
end
[~, k] = max(w0);

Q_c = zeros(N, 7);
psi = zeros(N, 1);
w = zeros(N, 1);
q_prev = [];
ps = ps0(k);
for i = 1:N
    [q, ps, info] = cinematica_inversa_impresion(R, P_c(i,:)', n, Qriel(i), q_prev, ps + deg2rad([-3 3]));%'
    if ~info.ok
        error('Punto %d no alcanzable: %s', i, mat2str(P_c(i,:), 3));
    end
    Q_c(i,:) = q;
    psi(i) = ps;
    w(i) = info.w;
    q_prev = q;
end
fprintf('Primer punto: psi = %.0f grados. Manipulabilidad en el circulo: minima %.2f\n', rad2deg(psi(1)), min(w));

% Aproximacion y retiro: h_aprox por encima del primer y del ultimo punto, con el mismo riel
% y el mismo psi. Asi la boquilla baja y sube en vertical y no pasa rasante sobre el cordon
arriba = [0; 0; h_aprox];
q_aprox = cinematica_inversa_impresion(R, P_c(1,:)' + arriba, n, Qriel(1), Q_c(1,:), psi(1));%'
q_retiro = cinematica_inversa_impresion(R, P_c(end,:)' + arriba, n, Qriel(end), Q_c(end,:), psi(end));%'

% Ida desde HOME hasta la aproximacion, bajada, subida y vuelta a HOME, en el espacio articular
t_i = (0:dt:T_ida - T_baja)';%'
t_b = (0:dt:T_baja)';%'
% El circulo arranca con el riel ya en movimiento: la bajada termina con esa misma velocidad
qd_ini = (Q_c(2,:) - Q_c(1,:)) / dt;
Q_ida = jtraj(q_home, q_aprox, t_i);
Q_baja = jtraj(q_aprox, Q_c(1,:), t_b, zeros(1, 7), qd_ini);
Q_sube = jtraj(Q_c(end,:), q_retiro, t_b);
Q_vuelta = jtraj(q_retiro, q_home, t_i);

% Movimiento completo: ida, bajada, circulo, subida y vuelta
Q = [Q_ida(1:end-1,:); Q_baja(1:end-1,:); Q_c; Q_sube(2:end,:); Q_vuelta(2:end,:)];
n_fuera = numel(t_i) + numel(t_b) - 2;             % muestras antes y despues del circulo
imprimiendo = [false(n_fuera, 1); true(N, 1); false(n_fuera, 1)];
t = (0:size(Q,1)-1)' * dt;%'

% Posicion del TCP en todo el movimiento y derivadas articulares por diferencias finitas
M = size(Q, 1);
P = zeros(M, 3);
for i = 1:M
    T = R.fkine(Q(i,:));
    P(i,:) = T.t';%'
end
Qd = zeros(M, 7);
Qdd = zeros(M, 7);
for j = 1:7, Qd(:,j) = gradient(Q(:,j), dt); end
for j = 1:7, Qdd(:,j) = gradient(Qd(:,j), dt); end

fprintf('Movimiento: %.0f s de ida (con %.0f s de bajada), %.1f s imprimiendo (circulo de %.2f m), %.0f s de vuelta\n', ...
        T_ida, T_baja, t_c(end), L, T_ida);

save('trayectoria.mat', 't', 'Q', 'Qd', 'Qdd', 'P', 'imprimiendo', 'P_c', 'n', 'N_ventana', ...
     'ps0', 'w0', 'psi', 'v_imp');

% Recorrido de la boquilla: ida desde HOME, circulo y vuelta
figure('Name', 'Recorrido');
plot3(P(~imprimiendo,1), P(~imprimiendo,2), P(~imprimiendo,3), '.', 'MarkerSize', 4); hold on;
plot3(P_c(:,1), P_c(:,2), P_c(:,3), 'LineWidth', 2);
plot3(P_c(1,1), P_c(1,2), P_c(1,3), 'o', 'MarkerSize', 7, 'LineWidth', 2);
text(P_c(1,1), P_c(1,2) - 0.25, P_c(1,3) + 0.3, 'inicio y fin', 'HorizontalAlignment', 'right');
axis equal; grid on; view(40, 25);
xlabel('X [m]'); ylabel('Y [m]'); zlabel('Z [m]');
legend('ida, bajada, subida y vuelta', 'capa circular', 'Location', 'northoutside', 'Orientation', 'horizontal');
title('Recorrido de la boquilla');
