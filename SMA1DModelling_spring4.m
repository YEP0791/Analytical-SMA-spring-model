d = 0.6*10^-3;
D = 4.2*10^-3;

secantModulus = 4;



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% Austenite Case

% define variables
syms tau zeta Y beta X


% input parameters / also see line 155 to input geometrical parameters

number_of_coils = 83;

L_0 = number_of_coils*d; % initial length

tM=secantModulus*10^9;

tA=34.2*10^9;

kAf=10^6*5.5;
kAs=10^6*5.5;

Af=52;

As=46;

Tamb = 24;

P = 1.5*4;


L = number_of_coils*pi*D;

hc = (2.68 + 0.11/sqrt(d))^2;

Tf = P/(pi*d*L*hc)+Tamb;



% evaluate critical stress for transition

tau2 = kAf * (Tf - Af) ;
tau4 = kAs * (Tf - As) ;


Fapp=linspace(0,16,500); % applied force
F=Fapp; % unit force


% the case 01 where low stress does not affect the heated stiffness

Tcr1=tau2/(d/2)*pi*d^4/32; % critical Moment of case 01, if Mtot < Mcr1, case 01 happens

beta_cr1 = Tcr1/(tA*pi*d^4/32) % the smallest curvature radius in case 01

% the relation of moment Mtot with curvature radius in case 01
Ttot1 = tA*pi*d^4/32*beta;




% the case 02 where stress induces lower stiffness

[tau,zeta] = solve(tau == (zeta*tM+(1-zeta)*tA)*Y*beta, ...
    zeta == (tau/kAf+Af-Tf)/(tau/kAf+Af-tau/kAs-As));

% define E

t = (zeta*tM+(1-zeta)*tA);
t = simplify(t);

% consider the critical case 02, where max stress reach Sigma4
tau_max_cr = subs(tau,Y,d/2);

beta_cr2 = double(solve(tau_max_cr == tau4))

zeta_cr2 = subs(zeta,beta,beta_cr2);

Y2_cr=tau2/tau4*tM/tA*d/2;

% the critical moment of case 02, if Mcr1 < Mtot < Mcr2, case 02 happens

Tcr2=double(int(int(2*pi*tA*Y^3*beta_cr2,X,0,1),Y,0,Y2_cr) + ...
    int(int(2*pi*(zeta_cr2*tM+(1-zeta_cr2)*tA)*Y^3*beta_cr2,X,0,1),Y,0,d/2) - ...
    int(int(2*pi*(zeta_cr2*tM+(1-zeta_cr2)*tA)*Y^3*beta_cr2,X,0,1),Y,0,Y2_cr));


% the general case 02
tau_max = subs(tau,Y,d/2);

zeta_max = subs(zeta,Y,d/2);

Y2 = d/2*tau2/tA*(zeta_max*tM+(1-zeta_max)*tA)/tau_max;

Y2 = simplify (Y2);

% the relation of moment Mtot with curvature radius in case 02

assume(beta_cr1 <= beta <= beta_cr2);

Ttot2 = int(int(2*pi*tA*Y^3*beta,X,0,1),Y,0,Y2) + ...
    int(int(2*pi*t*Y^3*beta,X,0,1),Y,0,d/2) - ...
    int(int(2*pi*t*Y^3*beta,X,0,1),Y,0,Y2);

assume(beta,"clear")


% if Mtot > Mcr2, case 03 happens
Y3 = tau2/beta/tA;
Y4 = tau4/beta/tM;

% the relation of moment Mtot with curvature radius in case 03


Ttot3 = int(int(2*pi*tA*Y^3*beta,X,0,1),Y,0,Y3) + ...
    int(int(2*pi*t*Y^3*beta,X,0,1),Y,0,Y4) - ...
    int(int(2*pi*t*Y^3*beta,X,0,1),Y,0,Y3) + ...
    int(int(2*pi*tM*Y^3*beta,X,0,1),Y,0,d/2) - ...
    int(int(2*pi*tM*Y^3*beta,X,0,1),Y,0,Y4);







%approximate the M(rho) function
beta_range = [linspace(0.01*beta_cr1,0.99*beta_cr1,100) linspace(beta_cr1,beta_cr2,100) linspace(1.01*beta_cr2,10*beta_cr2,100)];

for k=1:length(beta_range)

    k
    disp(['current_beta=' num2str(beta_range(k))])

    tic;

    if beta_range(k) < beta_cr1
        T_range(k) = double(subs(Ttot1,beta,beta_range(k)));
    elseif beta_range(k) <= beta_cr2
        T_range(k) = double(subs(Ttot2,beta,beta_range(k)));
    else
        T_range(k) = double(subs(Ttot3,beta,beta_range(k)));
    end

    iteration_times(k) = toc;
    disp(['iteration_time=' num2str(iteration_times(k))])

    total_time(k) = sum(iteration_times);
    disp(['total_time=' num2str(total_time(k))])
    disp(['          '])

end

T_range = real(T_range);

beta_range1 = [0 beta_range];
T_range1 = [0 T_range];

rho_range2 = sort(-beta_range);
M_range2 = sort(-T_range);


MtotFunction1 = @(x) interp1(beta_range1, T_range1, x, 'spline');
MtotFunction2 = @(x) interp1(rho_range2, M_range2, x, 'spline');


XX1 = beta_range1;
YY1 = T_range1;


% % solve for curvature

for i=1:length(F)


    Ttot=F(i).*D/2;
    if Ttot >= 0
        MtotFunction = @(x) MtotFunction1(x) - Ttot;
    else
        MtotFunction = @(x) MtotFunction2(x) - Ttot;
    end

    betaVector_A(i) = fzero(MtotFunction,(beta_cr2+beta_cr1)/2);



end
% Integrate Curvature and get heated structural deflection




tip_deflection_heated = betaVector_A*D/2*pi*D*number_of_coils;

structural_deflection_heated = tip_deflection_heated + L_0;




%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% Martensite Case 

% define variables
syms tau zeta Y beta X


% input parameters
tM=secantModulus*10^9;     % replace with modulus of detwinned martensite

tA=15.2*10^9;     % replace with modulus of twinned Martensite 

kAf=10^6*3;     % replace with kMf 

kAs=10^6*3;     % replace with kMs 

Af=6;          % replace with Ms 

As=2;          % replace with Mf 

Tf=24;          % replace with Ts 


% evaluate critical stress for transition

tau2 = kAf * (Tf - Af);
tau4 = kAs * (Tf - As);




% the case 01 where low stress does not affect the heated stiffness

Tcr1=tau2/(d/2)*pi*d^4/32; % critical Moment of case 01, if Mtot < Mcr1, case 01 happens

beta_cr1 = Tcr1/(tA*pi*d^4/32) % the smallest curvature radius in case 01

% the relation of moment Mtot with curvature radius in case 01
Ttot1 = tA*pi*d^4/32*beta;




% the case 02 where stress induces lower stiffness

[tau,zeta] = solve(tau == (zeta*tM+(1-zeta)*tA)*Y*beta, ...
    zeta == (tau/kAf+Af-Tf)/(tau/kAf+Af-tau/kAs-As));

% define E

t = (zeta*tM+(1-zeta)*tA);
t = simplify(t);

% consider the critical case 02, where max stress reach Sigma4
tau_max_cr = subs(tau,Y,d/2);

beta_cr2 = double(solve(tau_max_cr == tau4))

zeta_cr2 = subs(zeta,beta,beta_cr2);

Y2_cr=tau2/tau4*tM/tA*d/2;

% the critical moment of case 02, if Mcr1 < Mtot < Mcr2, case 02 happens

Tcr2=double(int(int(2*pi*tA*Y^3*beta_cr2,X,0,1),Y,0,Y2_cr) + ...
    int(int(2*pi*(zeta_cr2*tM+(1-zeta_cr2)*tA)*Y^3*beta_cr2,X,0,1),Y,0,d/2) - ...
    int(int(2*pi*(zeta_cr2*tM+(1-zeta_cr2)*tA)*Y^3*beta_cr2,X,0,1),Y,0,Y2_cr));


% the general case 02
tau_max = subs(tau,Y,d/2);

zeta_max = subs(zeta,Y,d/2);

Y2 = d/2*tau2/tA*(zeta_max*tM+(1-zeta_max)*tA)/tau_max;

Y2 = simplify (Y2);

% the relation of moment Mtot with curvature radius in case 02

assume(beta_cr1 <= beta <= beta_cr2);

Ttot2 = int(int(2*pi*tA*Y^3*beta,X,0,1),Y,0,Y2) + ...
    int(int(2*pi*t*Y^3*beta,X,0,1),Y,0,d/2) - ...
    int(int(2*pi*t*Y^3*beta,X,0,1),Y,0,Y2);

assume(beta,"clear")


% if Mtot > Mcr2, case 03 happens
Y3 = tau2/beta/tA;
Y4 = tau4/beta/tM;

% the relation of moment Mtot with curvature radius in case 03


Ttot3 = int(int(2*pi*tA*Y^3*beta,X,0,1),Y,0,Y3) + ...
    int(int(2*pi*t*Y^3*beta,X,0,1),Y,0,Y4) - ...
    int(int(2*pi*t*Y^3*beta,X,0,1),Y,0,Y3) + ...
    int(int(2*pi*tM*Y^3*beta,X,0,1),Y,0,d/2) - ...
    int(int(2*pi*tM*Y^3*beta,X,0,1),Y,0,Y4);





%approximate the M(rho) function
beta_range = [linspace(0.01*beta_cr1,0.99*beta_cr1,100) linspace(beta_cr1,beta_cr2,100) linspace(1.01*beta_cr2,6*beta_cr2,100)];

for k=1:length(beta_range)

    k
    disp(['current_beta=' num2str(beta_range(k))])

    tic;

    if beta_range(k) < beta_cr1
        T_range(k) = double(subs(Ttot1,beta,beta_range(k)));
    elseif beta_range(k) <= beta_cr2
        T_range(k) = double(subs(Ttot2,beta,beta_range(k)));
    else
        T_range(k) = double(subs(Ttot3,beta,beta_range(k)));
    end

    iteration_times(k) = toc;
    disp(['iteration_time=' num2str(iteration_times(k))])

    total_time(k) = sum(iteration_times);
    disp(['total_time=' num2str(total_time(k))])
    disp(['          '])

end

T_range = real(T_range);

beta_range1 = [0 beta_range];
T_range1 = [0 T_range];

rho_range2 = sort(-beta_range);
M_range2 = sort(-T_range);


MtotFunction1 = @(x) interp1(beta_range1, T_range1, x, 'spline');
MtotFunction2 = @(x) interp1(rho_range2, M_range2, x, 'spline');


XX2 = beta_range1;
YY2 = T_range1;




% % solve for curvature

for i=1:length(F)


    Ttot=F(i).*D/2;
    if Ttot >= 0
        MtotFunction = @(x) MtotFunction1(x) - Ttot;
    else
        MtotFunction = @(x) MtotFunction2(x) - Ttot;
    end

    betaVector_M(i) = fzero(MtotFunction,(beta_cr2+beta_cr1)/2);



end
% Integrate Curvature and get heated structural deflection




tip_deflection_unheated = betaVector_M*D/2*pi*D*number_of_coils;

structural_deflection_unheated = tip_deflection_unheated + L_0;

figure()
plot(Fapp,tip_deflection_unheated*1000);
xlim([0 7])




%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
contraction = structural_deflection_unheated - structural_deflection_heated;

contraction_strain = contraction./ structural_deflection_unheated;









% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% make plots



figure()

plot(Fapp,contraction_strain,'LineWidth',2); 

ylim([0, 0.8]);
xlim([0 8]);

title('modelling of contraction strain versus applied force')

xlabel('Applied Force (N)'); 

ylabel('Constrain Strain (%)');


figure()

plot(Fapp,contraction*1000,'LineWidth',2); 

ylim([0,400]);
xlim([0 8]);

title('modelling of contraction versus applied force')

xlabel('Applied Force (N)'); 

ylabel('Constrain (mm)');



















