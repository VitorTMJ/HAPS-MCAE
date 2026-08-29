clear;
clc;
close all;
format shortG

%% ================================================================
%  MCAE - Dinamica de ascensao de balao estratosferico
%
%  Item A: movimento vertical
%  Item B: tempo necessario para atingir 15 km
%  Item C: tracao nos quatro cabos
%  Item D: movimento lateral entre 15 e 20 km
%  Item E: empuxo minimo dos jatos
%
%  Metodo principal: Runge-Kutta de 4a ordem (RK4)
%  Busca do empuxo: metodo da bissecao
%
%  Observacao:
%  O coeficiente de arrasto do balao varia linearmente dentro
%  de cada faixa indicada no enunciado:
%
%     0 - 5 km   : Cd = 0.45 -> 0.40
%     5 - 15 km  : Cd = 0.30 -> 0.25
%     15 - 20 km : Cd = 0.45 -> 0.55
%
%  As descontinuidades em 5 km e 15 km representam a mudanca
%  de regime geometrico indicada no documento do trabalho.
%% ================================================================

P = parametros_modelo();

%% ================================================================
%  1. ANALISE DE INDEPENDENCIA DO PASSO
%% ================================================================

hs = [1.0 0.5 0.25 0.125];     % passos testados [s]
tol_passo = 0.1;                % tolerancia relativa [%]

nH = length(hs);

% Colunas:
% t15, vmax, amax, Tmax_cabo, x20, Fj
Q = zeros(nH,6);

resultados = cell(nH,1);

fprintf('\n====================================================\n')
fprintf(' ANALISE DE INDEPENDENCIA DO PASSO\n')
fprintf('====================================================\n')

for k = 1:nH

    fprintf('\nExecutando h = %.4f s ...\n',hs(k));

    resultados{k} = executar_modelo(P,hs(k));

    Q(k,:) = [ ...
        resultados{k}.metricas.t15, ...
        resultados{k}.metricas.vmax_A, ...
        resultados{k}.metricas.amax_A, ...
        resultados{k}.metricas.Tmax_C, ...
        resultados{k}.metricas.x20_D, ...
        resultados{k}.metricas.Fj_E ];

end

% Erro relativo entre dois refinamentos consecutivos
erro_passo = NaN(nH,6);
erro_max   = NaN(nH,1);

for k = 2:nH

    denominador = max(abs(Q(k,:)),eps);

    erro_passo(k,:) = ...
        abs(Q(k,:) - Q(k-1,:))./denominador*100;

    erro_max(k) = max(erro_passo(k,:));

end

TabelaConvergencia = table( ...
    hs(:), ...
    Q(:,1), ...
    Q(:,2), ...
    Q(:,3), ...
    Q(:,4), ...
    Q(:,5), ...
    Q(:,6), ...
    erro_max, ...
    'VariableNames',{ ...
    'h_s','t15_s','vmax_ms','amax_ms2', ...
    'Tmax_N','x20_m','Fj_N','erro_max_pct'});

disp(TabelaConvergencia)

% Primeiro passo refinado que satisfaz o criterio
indice_ok = find(erro_max < tol_passo,1,'first');

if isempty(indice_ok)

    warning(['Nenhum passo atingiu a tolerancia escolhida. ' ...
             'Utilizando o menor passo testado.']);

    indice_ok = nH;

end

h = hs(indice_ok);
OUT = resultados{indice_ok};

fprintf('\nPasso adotado: h = %.4f s\n',h)

if ~isnan(erro_max(indice_ok))
    fprintf('Erro maximo em relacao ao passo anterior: %.6f %%\n', ...
            erro_max(indice_ok));
end

%% ================================================================
%  2. RESULTADOS PRINCIPAIS
%% ================================================================

fprintf('\n====================================================\n')
fprintf(' RESULTADOS\n')
fprintf('====================================================\n')

fprintf('\nITEM A / B\n')
fprintf('Tempo ate 15 km: %.3f s = %.3f min\n', ...
    OUT.metricas.t15,OUT.metricas.t15/60);

fprintf('Velocidade maxima ate 15 km: %.4f m/s\n', ...
    OUT.metricas.vmax_A);

fprintf('Aceleracao maxima em modulo: %.4f m/s^2\n', ...
    OUT.metricas.amax_A);

fprintf('\nITEM C\n')
fprintf('Tracao maxima por cabo: %.3f N\n', ...
    OUT.metricas.Tmax_C);

fprintf('Fator de seguranca minimo: %.3f\n', ...
    OUT.C.FSmin);

fprintf('Massa total dos quatro cabos: %.3f kg\n', ...
    OUT.C.massaCabos);

fprintf('\nITEM D\n')
fprintf('Tempo entre 15 e 20 km: %.3f s = %.3f min\n', ...
    OUT.metricas.deltaT_D,OUT.metricas.deltaT_D/60);

fprintf('Deslocamento lateral em 20 km: %.3f m\n', ...
    OUT.metricas.x20_D);

fprintf('\nITEM E\n')
fprintf('Empuxo minimo constante dos jatos: %.3f N\n', ...
    OUT.metricas.Fj_E);

fprintf('Maior excursao relativa: %.5f %%\n', ...
    100*OUT.E.maxRazaoAbs);

%% ================================================================
%  3. GRAFICOS
%% ================================================================

% Trecho referente aos itens A, B e C
idxA = OUT.vertical.y <= P.y15 + 1e-8;

figure
tiledlayout(3,1)

nexttile
plot(OUT.vertical.t(idxA),OUT.vertical.y(idxA)/1000,'LineWidth',1.5)
grid on
ylabel('y [km]')
title('Item A - Posicao vertical')

nexttile
plot(OUT.vertical.t(idxA),OUT.vertical.v(idxA),'LineWidth',1.5)
grid on
ylabel('v_y [m/s]')
title('Velocidade vertical')

nexttile
plot(OUT.vertical.t(idxA),OUT.C.a(idxA),'LineWidth',1.5)
grid on
xlabel('Tempo [s]')
ylabel('a_y [m/s^2]')
title('Aceleracao vertical')

figure
plot(OUT.vertical.y(idxA)/1000,OUT.C.T(idxA),'LineWidth',1.5)
grid on
xlabel('Altitude [km]')
ylabel('Tracao por cabo [N]')
title('Item C - Tracao nos cabos')

figure
plot(OUT.D.y/1000,OUT.D.x,'LineWidth',1.5)
grid on
xlabel('Altitude [km]')
ylabel('Deslocamento lateral x [m]')
title('Item D - Deriva lateral sem correcao')

figure
plot(OUT.E.y/1000,100*abs(OUT.E.x)./OUT.E.y,'LineWidth',1.5)
hold on
yline(1,'--','Limite de 1%')
grid on
xlabel('Altitude [km]')
ylabel('|x|/y [%]')
title('Item E - Excursao lateral com jatos')

figure
y_plot = linspace(0,P.y20,500);
Cd_plot = arrayfun(@(yy) Cd_balao(yy,P),y_plot);
plot(y_plot/1000,Cd_plot,'LineWidth',1.5)
grid on
xlabel('Altitude [km]')
ylabel('C_{D,b}')
title('Coeficiente de arrasto adotado para o balao')

figure
plot(OUT.vertical.y/1000, OUT.C.CdCap, ...
    'LineWidth',1.5)
grid on
xlabel('Altitude [km]')
ylabel('C_{D,c}')
title('Coeficiente de arrasto da capsula ao longo da ascensao')

%% ================================================================
%                       FUNCOES LOCAIS
%% ================================================================

function P = parametros_modelo()

    %% Constantes fisicas
    P.g    = 9.80665;
    P.Rar  = 287.05;
    P.RHe  = 2077.1;

    %% Atmosfera
    P.p0 = 1.01325e5;
    P.T0 = 288.15;
    P.L  = -0.0065;

    % Lei de Sutherland
    P.mu_ref = 1.716e-5;
    P.Tmu    = 273.15;
    P.Suth   = 110.4;

    P.T11 = P.T0 + P.L*11000;

    P.p11 = P.p0*(P.T11/P.T0)^ ...
        (-P.g/(P.Rar*P.L));

    %% Massas
    P.mHe = 112;
    P.mb  = 88;
    P.mc  = 500;

    % Massa estrutural explicitamente submetida ao peso,
    % pois o peso do He ja esta descontado no empuxo liquido.
    P.mEstrutura = P.mb + P.mc;

    % Massa total acelerada
    P.M = P.mHe + P.mb + P.mc;

    %% Altitudes importantes
    P.y5  = 5000;
    P.y11 = 11000;
    P.y15 = 15000;
    P.y20 = 20000;

    %% Capsula
    P.Rcap = 1;
    P.Dcap = 2;
    P.Lcap = 6;

    P.Sref = pi*P.Rcap^2;

    % Area molhada: cone + cilindro + hemisferio
    P.Swet = pi*(sqrt(5) + 8);

    f = P.Lcap/P.Dcap;

    P.FF = ...
        1 + 1.5/f^(3/2) + 7/f^3;

    P.Kforma = P.FF*P.Swet/P.Sref;

    % Condicao de referencia de Kamakoli
    P.Cd_ref  = 0.194;
    P.ReD_ref = 1e5;

    % Converte a condicao de referencia para Reynolds
    % baseado no comprimento total da capsula.
    P.ReL_ref = ...
        P.ReD_ref*(P.Lcap/P.Dcap);

    P.Cf_ref = Cf_Schultz(P.ReL_ref);

    % Regularizacao somente para velocidades muito pequenas
    P.Re_min_Cf = 1e4;

    %% Cabos - Vectran
    P.cabo.n       = 4;
    P.cabo.L       = 30;
    P.cabo.lambda  = 10.3e-3;     % kg/m
    P.cabo.ruptura = 14.22e3;     % N

    %% Vento
    P.Vvento = 100/3.6;            % 100 km/h -> m/s

    % Aproximacao da contribuicao lateral da capsula:
    % area aerodinamica equivalente 3% maior que a do balao.
    P.fatorAreaLateral = 1.03;

    %% Item E
    P.limiteExcursao = 0.01;

    % Tolerancia relativa da bissecao em F
    P.tolF = 1e-6;

end

function OUT = executar_modelo(P,h)

    %% A + extensao vertical ate 20 km
    vertical = simular_vertical(P,h);

    %% C - pos-processamento da solucao vertical
    C = pos_processar_vertical(P,vertical);

    %% D - movimento horizontal sem jatos
    D = simular_horizontal(P,h,vertical,0);

    %% E - busca do empuxo minimo
    E = dimensionar_jato(P,h,vertical);

    %% Metricas utilizadas na convergencia
    idxA = vertical.y <= P.y15 + 1e-8;

    metricas.t15 = vertical.t15;
    metricas.vmax_A = max(vertical.v(idxA));
    metricas.amax_A = max(abs(C.a(idxA)));
    metricas.Tmax_C = max(C.T(idxA));
    metricas.x20_D = D.x(end);
    metricas.deltaT_D = vertical.t20 - vertical.t15;
    metricas.Fj_E = E.Fj;

    OUT.vertical = vertical;
    OUT.C = C;
    OUT.D = D;
    OUT.E = E;
    OUT.metricas = metricas;

end

function sol = simular_vertical(P,h)

    % Estado:
    % z(1) = altitude
    % z(2) = velocidade vertical

    f = @(t,z) dinamica_vertical(t,z,P);

    t_atual = 0;
    z_atual = [0;0];

    t = t_atual;
    Z = z_atual.';

    % Fronteiras em que ha mudanca de modelo.
    alvos = [P.y5 P.y11 P.y15 P.y20];
    tempos_alvo = zeros(size(alvos));

    for k = 1:length(alvos)

        [ts,Zs] = integrar_ate_altura( ...
            f,t_atual,z_atual,h,alvos(k));

        t = [t; ts(2:end)]; %#ok<AGROW>
        Z = [Z; Zs(2:end,:)]; %#ok<AGROW>

        t_atual = ts(end);
        z_atual = Zs(end,:).';
        tempos_alvo(k) = t_atual;

    end

    sol.t = t;
    sol.y = Z(:,1);
    sol.v = Z(:,2);

    sol.t5  = tempos_alvo(1);
    sol.t11 = tempos_alvo(2);
    sol.t15 = tempos_alvo(3);
    sol.t20 = tempos_alvo(4);

end

function dz = dinamica_vertical(~,z,P)

    y = max(z(1),0);
    v = z(2);

    [~,~,rho,~,rhoHe] = atmosfera(y,P);
    [Vb,~,Ab,Cdb] = geometria_balao(y,P);

    % Arrasto do balao
    Db = 0.5*rho*Cdb*Ab*v*abs(v);

    % Arrasto da capsula
    [Dc,~,~] = arrasto_capsula(y,v,P);

    % Empuxo liquido: Arquimedes menos peso do He
    E_liq = (rho-rhoHe)*Vb*P.g;

    % Segunda lei de Newton
    a = (E_liq - P.mEstrutura*P.g - Db - Dc)/P.M;

    dz = [v;a];

end

function [t,Z] = integrar_ate_altura(f,t0,z0,h,y_alvo)

    t = t0;
    z = z0;

    T = t;
    Z = z.';

    contador = 0;

    while z(1) < y_alvo

        contador = contador + 1;

        if contador > 1e6
            error('Numero excessivo de passos na integracao vertical.')
        end

        z_teste = passo_RK4(f,t,z,h);

        if z_teste(1) >= y_alvo

            % Busca um subpasso tau <= h que termine
            % exatamente na altitude de transicao.
            tau_inf = 0;
            tau_sup = h;

            for j = 1:45

                tau = 0.5*(tau_inf + tau_sup);
                z_tau = passo_RK4(f,t,z,tau);

                if z_tau(1) < y_alvo
                    tau_inf = tau;
                else
                    tau_sup = tau;
                end

            end

            tau = 0.5*(tau_inf + tau_sup);

            z = passo_RK4(f,t,z,tau);
            t = t + tau;
            z(1) = y_alvo;

            T(end+1,1) = t;      %#ok<AGROW>
            Z(end+1,:) = z.';    %#ok<AGROW>

            break

        else

            t = t + h;
            z = z_teste;

            T(end+1,1) = t;      %#ok<AGROW>
            Z(end+1,:) = z.';    %#ok<AGROW>

        end

    end

    t = T;

end

function z_np1 = passo_RK4(f,t,z,h)

    % Runge-Kutta classico de quarta ordem
    k1 = f(t,z);
    k2 = f(t + h/2, z + h*k1/2);
    k3 = f(t + h/2, z + h*k2/2);
    k4 = f(t + h,   z + h*k3);

    z_np1 = z + h*(k1 + 2*k2 + 2*k3 + k4)/6;

end

function C = pos_processar_vertical(P,vertical)

    N = length(vertical.t);

    a     = zeros(N,1);
    Tcab  = zeros(N,1);
    theta = zeros(N,1);
    FS    = zeros(N,1);
    CdCap = zeros(N,1);
    ReCap = zeros(N,1);

    for k = 1:N

        y = vertical.y(k);
        v = vertical.v(k);

        dz = dinamica_vertical(vertical.t(k),[y;v],P);
        a(k) = dz(2);

        [Dc,CdCap(k),ReCap(k)] = arrasto_capsula(y,v,P);
        [~,Rb,~,~] = geometria_balao(y,P);

        if Rb >= P.cabo.L
            error('Raio do balao maior que o comprimento do cabo.')
        end

        theta(k) = asin(Rb/P.cabo.L);

        % 4*T*cos(theta) - Dc - mc*g = mc*a
        Tcab(k) = ...
            (P.mc*(P.g+a(k)) + abs(Dc))/ ...
            (P.cabo.n*cos(theta(k)));

        FS(k) = P.cabo.ruptura/Tcab(k);

    end

    C.a     = a;
    C.T     = Tcab;
    C.theta = theta;
    C.FS    = FS;
    C.CdCap = CdCap;
    C.ReCap = ReCap;

    C.FSmin = min(FS);
    C.massaCabos = P.cabo.n*P.cabo.L*P.cabo.lambda;

end

function sol = simular_horizontal(P,h,vertical,Fj)

    % A trajetoria vertical e usada como entrada conhecida
    yfun = @(tt) interp1(vertical.t,vertical.y,tt,'pchip');

    t = vertical.t15;
    tf = vertical.t20;

    q = [0;0];       % q(1)=x ; q(2)=vx

    T = t;
    Q = q.';

    f = @(tt,qq) dinamica_horizontal(tt,qq,P,yfun,Fj);

    while t < tf - 1e-12

        hh = min(h,tf-t);
        q = passo_RK4(f,t,q,hh);
        t = t + hh;

        T(end+1,1) = t;       %#ok<AGROW>
        Q(end+1,:) = q.';     %#ok<AGROW>

    end

    y = interp1(vertical.t,vertical.y,T,'pchip');

    sol.t  = T;
    sol.y  = y;
    sol.x  = Q(:,1);
    sol.vx = Q(:,2);
    sol.Fj = Fj;

end

function dq = dinamica_horizontal(t,q,P,yfun,Fj)

    vx = q(2);
    y = yfun(t);

    [~,~,rho,~,~] = atmosfera(y,P);
    [~,~,Ab,Cdb] = geometria_balao(y,P);

    % Area equivalente: balao + 3% para aproximar a capsula
    Aeq = P.fatorAreaLateral*Ab;

    % Velocidade relativa entre o ar e o conjunto
    vrel = P.Vvento - vx;

    Dx = 0.5*rho*Cdb*Aeq*vrel*abs(vrel);
    ax = (Dx-Fj)/P.M;

    dq = [vx;ax];

end

function E = dimensionar_jato(P,h,vertical)

    % G(F) > 0: limite de 1% violado
    % G(F) <= 0: empuxo suficiente
    [G0,~] = criterio_jato(0,P,h,vertical);

    if G0 <= 0

        Fj = 0;
        sol = simular_horizontal(P,h,vertical,Fj);
        iter = 0;

    else

        F_inf = 0;
        F_sup = 1000;

        [Gsup,~] = criterio_jato(F_sup,P,h,vertical);

        while Gsup > 0

            F_sup = 2*F_sup;

            if F_sup > 1e6
                error('Nao foi possivel limitar a excursao lateral.')
            end

            [Gsup,~] = criterio_jato(F_sup,P,h,vertical);

        end

        iter = 0;

        while true

            iter = iter + 1;
            F_mid = 0.5*(F_inf+F_sup);

            [Gmid,~] = criterio_jato(F_mid,P,h,vertical);

            if Gmid > 0
                F_inf = F_mid;
            else
                F_sup = F_mid;
            end

            erroF = (F_sup-F_inf)/max(F_mid,1);

            if erroF < P.tolF || iter >= 80
                break
            end

        end

        Fj = F_sup;
        sol = simular_horizontal(P,h,vertical,Fj);

    end

    razaoAbs = max(abs(sol.x)./sol.y);

    if razaoAbs > P.limiteExcursao*(1+1e-3)
        warning(['O empuxo encontrado limita a deriva positiva, ' ...
                 'mas provocou sobrecorrecao superior a 1%%.'])
    end

    E = sol;
    E.Fj = Fj;
    E.iteracoes = iter;
    E.maxRazaoAbs = razaoAbs;

end

function [G,sol] = criterio_jato(Fj,P,h,vertical)

    sol = simular_horizontal(P,h,vertical,Fj);

    % A bissecao usa a excursao no sentido do vento
    % para preservar monotonicidade.
    razao = max(sol.x./sol.y);

    G = razao - P.limiteExcursao;

end

function [T,p,rho,mu,rhoHe] = atmosfera(y,P)

    if y <= P.y11

        T = P.T0 + P.L*y;
        p = P.p0*(T/P.T0)^(-P.g/(P.Rar*P.L));

    else

        T = P.T11;
        p = P.p11*exp(-P.g*(y-P.y11)/(P.Rar*T));

    end

    rho = p/(P.Rar*T);
    rhoHe = p/(P.RHe*T);

    % Viscosidade dinamica pela lei de Sutherland
    mu = P.mu_ref* ...
        (T/P.Tmu)^(3/2)* ...
        (P.Tmu+P.Suth)/(T+P.Suth);

end

function [Vb,Rb,Ab,Cdb] = geometria_balao(y,P)

    [~,~,~,~,rhoHe] = atmosfera(y,P);

    % Massa de He constante
    Vb = P.mHe/rhoHe;

    % Esfera de volume equivalente
    Rb = (3*Vb/(4*pi))^(1/3);
    Ab = pi*Rb^2;

    % Cd variavel com a altitude
    Cdb = Cd_balao(y,P);

end

function Cdb = Cd_balao(y,P)

    % Interpolacao linear dos intervalos fornecidos no enunciado.
    % A direcao da variacao dentro de cada faixa e uma hipotese
    % adicional de modelagem.

    if y < P.y5

        % 0 - 5 km: 0.45 -> 0.40
        Cdb = 0.45 - ...
            (0.45-0.40)*(y/P.y5);

    elseif y < P.y15

        % 5 - 15 km: 0.30 -> 0.25
        Cdb = 0.30 - ...
            (0.30-0.25)* ...
            ((y-P.y5)/(P.y15-P.y5));

    else

        % 15 - 20 km: 0.45 -> 0.55
        yEf = min(y,P.y20);

        Cdb = 0.45 + ...
            (0.55-0.45)* ...
            ((yEf-P.y15)/(P.y20-P.y15));

    end

end

function [Dc,Cd,ReL] = arrasto_capsula(y,v,P)

    [~,~,rho,mu,~] = atmosfera(y,P);

    velocidade = abs(v);

    if velocidade < 1e-10

        Dc  = 0;
        Cd  = P.Cd_ref;
        ReL = 0;
        return

    end

    ReL = rho*velocidade*P.Lcap/mu;

    % Regularizacao no inicio da subida
    ReEf = max(ReL,P.Re_min_Cf);

    Cf = Cf_Schultz(ReEf);

    Cd = ...
        P.Cd_ref + ...
        P.Kforma*(Cf-P.Cf_ref);

    Dc = 0.5*rho*Cd*P.Sref*v*abs(v);

end

function Cf = Cf_Schultz(Re)

    Cf = 0.427/(log10(Re)-0.407)^2.64;

end
