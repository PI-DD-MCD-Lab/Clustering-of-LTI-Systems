clear; clc; close all;
rng('default')
 c = parcluster('local');
  c.NumWorkers = 50;  
  parpool(c.NumWorkers);
%d  = 20;                % the order of FIR 
%d  = 40; 
d  = 40; 

fs          = 25600;  % sampling rate

 
nk = 1;%1; % input delay (in number of samples)
num_iters = 4000;%4000;  % The number of total iterations 
burn_in =  1500;  % The number of burn-in iterations 

kernel_class = {'DC'}; % the kernel type
criteria = 'BIC';

 
%method = {'LS-K'}; %0.2455
method = {'RLS-K'}; %0.2455
%method = {'ML(true)'};
%method = {'ML(BIC)'};
%method = {'BDPMM'};
%method = {'SFMM'};
%method = {'ECD'};

%path = '/Users/xiaoquantang/Downloads/sftp_download/1.0kW';
path = '/home/tangxiaoquan/1.0kW';

addpath([path '/TDMS_reader'])
addpath([path '/current'])
addpath([path '/vibration'])
addpath([path '/basis functions'])
% filename = '1000W_0_00_current_intercoil.tdms';  % Replace with actual path/filename
% 
% %filename = '1000W_0_00_vibration_intercoil.tdms';  % Replace with actual path/filename
% 
% % Load the file into a nested structure
% dataStruct = TDMS_getStruct(filename);
% v_ic_0_00 = dataStruct.Log.cDAQ1Mod1_ai3.data;

%% % 41 48 17 69 

current={'1000W_0_00_current_intercoil.tdms',  1; %healthy
          %'1000W_2_00_current_intercoil.tdms', 1;
          %'1000W_0_68_current_intercoil.tdms', 1;
          '1000W_0_81_current_intercoil.tdms', 2;
          %'1000W_7_56_current_intercoil.tdms', 1;
          %'1000W_0_00_current_interturn.tdms',  0;
          '1000W_2_26_current_interturn.tdms',  3;
          %'1000W_2_70_current_interturn.tdms',  2;         
          %'1000W_3_35_current_interturn.tdms', 3; 
          %'1000W_4_41_current_interturn.tdms', 4; 
          '1000W_6_48_current_interturn.tdms', 4; 
          %'1000W_12_17_current_interturn.tdms', 6;
          '1000W_21_69_current_interturn.tdms',  5
          }; % current signal
vibration={'1000W_0_00_vibration_intercoil.tdms', 1;
          %'1000W_2_00_vibration_intercoil.tdms',  1;
          %'1000W_0_68_vibration_intercoil.tdms', 1;
          '1000W_0_81_vibration_intercoil.tdms', 2;
          %'1000W_7_56_vibration_intercoil.tdms', 1;
          %'1000W_0_00_vibration_interturn.tdms',  0;
          '1000W_2_26_vibration_interturn.tdms',  3;
          %'1000W_2_70_vibration_interturn.tdms',  2;

          %'1000W_3_35_vibration_interturn.tdms',  3;

          %'1000W_4_41_vibration_interturn.tdms',  4;
          '1000W_6_48_vibration_interturn.tdms',  4;
          %'1000W_12_17_vibration_interturn.tdms'  6;
          '1000W_21_69_vibration_interturn.tdms'  5
          };
numCluster = size(current,1); % the number of clusters
T = 512; 
% the number of input-output data in each system
%T= 100;


%start = 0;
%Ns = 2;
%Ns = 2; % the number of systems in each cluster
%mc = 100;
mc = 50;

Ns_T = [2 2 2 2 4];
%c_all = zeros(Ns_T*T,K);
class = {'magnitute'}; %clarke
%class = {'clarke'}; %clarke
flag_filter = 0; % 0: not apply a band-pass filter
outlier_filter = {'MAE'};%{'MAE'}; %1: Hampel, Median Absolute Deviation(MAD)
segment_filter = 0;
Nf  = 100;
fre_high = 2000;

parfor rep = 1:mc
    for i=1:numCluster
        dataStruct = TDMS_getStruct(current{i});
        c0 = dataStruct.Log.cDAQ1Mod2_ai0.data;
        c0 = resample(c0,256,1000);
        num1 = size(c0,2);
        c2 = dataStruct.Log.cDAQ1Mod2_ai2.data;
        c2 = resample(c2,256,1000);
        num2 = size(c2,2);
        c3 = dataStruct.Log.cDAQ1Mod2_ai3.data;
        c3 = resample(c3,256,1000);
        num3 = size(c2,2);
        dataStructy = TDMS_getStruct(vibration{i});
        try 
            y = dataStructy.Log.cDAQ1Mod1_ai3.data;
        catch
            y = dataStructy.Log.cDAQ1Mod1_ai0.data;
        end
        num4 = size(y,2); 
    
        % Stack signals into matrix
        temp = min([num1,num2,num3,num4]);
        X = [c0(1:temp)', c2(1:temp)', c3(1:temp)', y(1:temp)'];
        % Step 1: Compute median for each column
        med = median(X, 1);      
        % Step 2: Compute MAD for each column
        MAD = median(abs(X - med), 1);
        % Avoid division by zero
        eps_val = 1e-8;
        MAD = MAD + eps_val;      
        % Step 3: Compute normalized deviation (robust z-score)
        Z = abs(X - med) ./ MAD;    

    
        %c0 = c0(start+1:start+Ns_T(i)*T)';
        %c2 = c2(start+1:start+Ns_T(i)*T)';
        %c3 = c3(start+1:start+Ns_T(i)*T)';

        c0 = c0(1+(rep-1)*(Ns_T(i)*T): (Ns_T(i)*T)*rep )';
        c2 = c2(1+(rep-1)*(Ns_T(i)*T): (Ns_T(i)*T)*rep )';
        c3 = c3(1+(rep-1)*(Ns_T(i)*T): (Ns_T(i)*T)*rep )';
       
    
    
        switch class{1}
            case 'magnitute'
                if flag_filter==0
                    c_all{rep,i} = sqrt(c0.^2+c2.^2+c3.^2);
                    y_all{rep,i} = y(1+(rep-1)*(Ns_T(i)*T): (Ns_T(i)*T)*rep )';
                else
                    i_mag = sqrt(c0.^2+c2.^2+c3.^2);
                    [b,a] = butter(4,[10 fre_high]/(fs/2),'bandpass');
                    c_all{rep,i} = filtfilt(b,a,i_mag);
    
                    [b,a] = butter(4,[10 fre_high]/(fs/2),'bandpass');
                    y = filtfilt(b,a,y);
                    y_all{rep,i} = y(1+(rep-1)*(Ns_T(i)*T): (Ns_T(i)*T)*rep )';
                end
            case 'clarke'
                i_alpha = 2/3*(c0-0.5*c2-0.5*c3);
                i_beta = 2/3*(sqrt(3)/2*(c2-c3));
                if flag_filter==0
                    c_all{rep,i} = sqrt(i_alpha.^2+i_beta.^2);
                    y_all{rep,i} = y(1+(rep-1)*(Ns_T(i)*T): (Ns_T(i)*T)*rep )';
                else
                    i_mag = sqrt(i_alpha.^2+i_beta.^2);
                    [b,a] = butter(4,[10 fre_high]/(fs/2),'bandpass');
                    c_all{rep,i} = filtfilt(b,a,i_mag); 
    
                    [b,a] = butter(4,[10 fre_high]/(fs/2),'bandpass');
                    y = filtfilt(b,a,y);
                    y_all{rep,i} = y(1+(rep-1)*(Ns_T(i)*T): (Ns_T(i)*T)*rep )';                
                end
        end
 
    
    end

end




parfor rep=1:mc
    %all_fir     = [];                 % Collected FIR parameter rows
    %true_labels = [];                 % Ground truth labels
    idx = 0;
    Y_all = zeros(T,1,sum(Ns_T));
    u_all = zeros(T,1,sum(Ns_T));
    all_fir = zeros(sum(Ns_T),d);
    true_labels = zeros(sum(Ns_T),1);

    for i = 1:numCluster 
        
        for j = 1:Ns_T(i)
            idx = idx +1;

            idx_start = (j-1)*T + 1; 
            y_i       = y_all{rep,i}(idx_start : idx_start + T - 1); 
            u_i = c_all{rep,i}(idx_start : idx_start + T - 1); 
            %%
            % { 
            %Y_all = [Y_all;y_i];
            %u_all = [u_all;u_i];
            % if i==1
            %     Y_all(:,:, j) = y_i;
            %     u_all(:,:, j) = u_i;
            % else
            %     Y_all(:,:,sum(Ns_T(1:i-1))+j) = y_i;
            %     u_all(:,:,sum(Ns_T(1:i-1))+j) = u_i;
            % end 
            Y_all(:,1,idx) = y_i;
            u_all(:,1,idx) = u_i;

            %true_labels = [true_labels; current{i,2}];
            true_labels(idx) = current{i,2};
             switch method{1}  
                 case 'RLS-K'        
                    id_data = iddata(y_i,u_i,1/fs);
    
                    %[ ir, Model_i, estinfo] = rfir_fmins_ts2('DC', id_data, d); 
                    [ir,Model_i, estinfo] = rfir_fmins_ms('DC', id_data,d); 
                    
                    % Truncate/pad to desired FIR length
                    if length(ir) >= d
                        theta = ir(1:d);
                    else
                        theta = [ir; zeros(d - length(ir), 1)];
                    end
    
                    % Collect
                    %all_fir     = [all_fir; theta']; 
                    all_fir(idx,:) = theta';
                 case 'LS-K'
                    
                    %id_data =  iddata(y_i,u_i,1/fs);
                    
                    %[Phi_i, Y_i] = data_reshape(id_data,d,nk,1);
                    % extract signals
                    %y = id_data.OutputData;
                    %u = id_data.InputData;
                    y = y_i;
                    u = u_i;
                    % parameters
                    %nk = 20;     % input delay
                    %d  = 30;     % FIR order
                    
                    % shift input according to delay
                    u_shift = u(1:end-nk);
                    
                    % construct regressor matrix using Toeplitz
                    Phi_full = toeplitz(u_shift, u_shift(1:d));
                    
                    % remove invalid initial rows
                    Phi_i = Phi_full(d:end,:);
                    
                    % align output
                    Y_i = y(nk+d:end);                
    
                    Theta_ls_i = (Phi_i'*Phi_i)\(Phi_i'*Y_i);            
                    %all_fir     = [all_fir; Theta_ls_i'];  
                    all_fir(idx,:) =  Theta_ls_i';
                    
             end
              
        end    
    
         
    end
    Y_all_cell{rep} = Y_all;
    u_all_cell{rep} = u_all;
    all_fir_cell{rep} = all_fir;
    true_labels_cell{rep} = true_labels;
end

%numCluster = K;

parfor rep = 1:mc

     true_labels = true_labels_cell{rep};
     data = Y_all_cell{rep};
     u_all = u_all_cell{rep};
     all_fir = all_fir_cell{rep};
     K = numCluster;
     switch method{1}  
         case 'RLS-K'
    
    %                 true_labels = [true_labels; data_files{i,3}];
            %%  K-means clustering
 
            % all_fir = all_fir_cell{rep};
            opts        = statset('MaxIter', 500, 'Display', 'off');
            [idx, ~]    = kmeans(all_fir, K, 'Replicates', 10, 'Options', opts);
            
            ami_rls(rep) = AMI(true_labels, idx);
            %fprintf('adjusted mutual information: %.4f\n', ami);              
    
         case 'LS-K'
    
    
            %%  K-means clustering
 
            %all_fir = all_fir_cell{rep};
            opts        = statset('MaxIter', 500, 'Display', 'off');
            [idx, ~]    = kmeans(all_fir, K, 'Replicates', 10, 'Options', opts);
    
            ami_ls(rep) = AMI(true_labels, idx);
            %fprintf('adjusted mutual information: %.4f\n', ami);    
    
         case 'BDPMM'

            % data = Y_all_cell{rep};
            % u_all = u_all_cell{rep};
            N = size(data,3);
              % { 
            %u_all = u_all;
            % data = Y_all;
    
            %T= T-nk+1; 
    
            % --------------------------------------------
            % Initialise Gamma_0 
            % --------------------------------------------
    
            a_c = 1;
            b_c = 1;
            a_sigma = 1;
            b_sigma = 1;
            a_alpha=1;
            b_alpha=1;
            %epsilon = 0.05;  
            epsilon = 0.05; 
    
            %M=5; 
            M=50;
    
            step_lambda = 0.02;
            step_rho = 0.02;
    
            % --------------------------------------------
            % initialise alpha
            % --------------------------------------------   
            alpha = gamrnd(a_alpha, 1/b_alpha);
    
    
            % --------------------------------------------
            % initialise pi 
            % --------------------------------------------
            % sample from GEM distribution 
    
            v = [];
            pi0 = [];
            total = 0;
    
            while 1
                v_k = betarnd(1,alpha);
                pi_k = v_k*(1-total);
                pi0 = [pi0;pi_k];
                total = total + pi_k;
    
                if 1-total< epsilon
                    break
                end   
            end
    
            % make sure sum(pi0(1:N_pi+1))=1
            N_pi = size(pi0,1);
            pi0(N_pi+1) =  1-sum(pi0) ; 
            K_pi = N_pi+1;
            K = K_pi;
    
            % --------------------------------------------
            % initialise l_i, i=1,...,N.
            % --------------------------------------------    
            l = zeros(N,1);
            Ns = zeros(K,1); 
            for ii=1:N 
               [~,select] = max( mnrnd(1,pi0) );  
               l(ii) = select; 
               Ns(select) = Ns(select)+1;
            end
    
            % relabel l_i, 
            l_ini = l;
            for jj=1:K_pi   
                if Ns(jj)==0
                   l(l_ini>=jj) = l(l_ini>=jj)-1;
                   K = K-1;
                end
            end
            Ns = Ns(Ns~=0);
            %K
            %fprintf('Initial number of cluster: '), disp(K)
            %fprintf('Initial labels: '), disp(l')      
    
    
            % --------------------------------------------
            % initialise eta_k, theta_k, k=1,...,K.
            % --------------------------------------------
            Theta = zeros(d,K);
            Psi = {}; 
    
            for k=1:K
    
                Ps = zeros(d,d); 
                switch kernel_class{1}          
                    case 'DC' 
                         scale_c = 1/gamrnd(a_c,1/b_c); 
                         lambda = rand;
                         rho = -1+2*rand;
                         hyper = [lambda, rho, log(scale_c)];
                         for dk = 1:d
                             for dj = 1:d
                                 Ps(dk,dj) = abs(hyper(1))^((dk+dj)/2)*hyper(2)^(abs(dk-dj)) ;
                             end
                         end
    
                    case 'TC' 
                        scale_c = 1/gamrnd(a_c,1/b_c); 
                        lambda = rand;
                        hyper = [lambda, log(scale_c)];
                        t_tc=abs(hyper(1)).^(1:d); %exp(-beta*[1:nb])
                        for dk=1:d
                            for dj=1:d
                                Ps(dk,dj) =min(t_tc(dk),t_tc(dj));
                            end
                        end       
    
                    case 'DI' 
                        scale_c = 1/gamrnd(a_c,1/b_c); 
                        lambda = rand;
                        hyper = [lambda, log(scale_c)];
                        t_di=abs(hyper(1)).^(1:d); %exp(-beta*[1:nb])
                        for dk=1:d
                            %for dj=1:d
                                Ps(dk,dk) = t_di(dk);
                            %end
                        end  
    
                    case 'SS' 
                        scale_c = 1/gamrnd(a_c,1/b_c); 
                        lambda = rand;
                        hyper = [lambda, log(scale_c)];
                        t_ss=abs(hyper(1)).^(1:d);%exp(-beta*[1:nb])
                        for dk=1:d
                            for dj=1:d
                                Ps(dk,dj) = t_ss(dk)*t_ss(dj)*min(t_ss(dk),t_ss(dj))/2-min(t_ss(dk),t_ss(dj))^3/6;
                            end
                        end
                end     
    
                try 
                    Ls = chol(Ps)'* sqrt(exp(hyper(end)));
    
                catch
                    Ls = chol(Ps + 1e-4*eye(d))'* sqrt(exp(hyper(end)));
    
                end         
    
                Psi(:,:,k) = {hyper};
                theta_k = Ls * mvnrnd(zeros(d,1),eye(d))';
                Theta(:, k) = theta_k;             
    
            end
    
            % --------------------------------------------
            % initialise sigma_i^2, i=1,...,N. 
            % --------------------------------------------  
    
            Sigma = zeros(N,1);
            for ii=1:N  
                Sigma(ii) = 1/gamrnd(a_sigma,1/b_sigma);           
            end   
    
            % -------------------------------------------- 
            % Bayesian inference for DPLRMM
            % --------------------------------------------
    
            [paramsalpha, paramsl, paramsTheta, paramsSigma, paramsPsi] = Bayesian_Inference_bdpmm(data,u_all,kernel_class, d, N,T,num_iters, nk, Ns, K, alpha, l, Psi, Theta, Sigma, a_sigma, b_sigma, a_c,b_c, a_alpha, b_alpha, M,step_lambda,step_rho,burn_in);    
            [para_temp] = bdpmm_summary_final(true_labels,N,K,d,zeros(d,1),paramsl,zeros(d,1),1,burn_in)
            %paramsl_mc(repmc).paramsl = paramsl;
            params_mc(rep).para_temp = para_temp;
            %}    
         case 'ECD'
             outputs = data(:,:)';%Y_all(:,:)';
             inputs = u_all(:,:)';
            [n,numCols] = size(outputs); 
    
            tic
            DistExtended = zeros(n,n);
    
             if (numCols > 2^7)
                InputCeps = zeros(n,size(ifft(log(pwelch(inputs(1,:),[],[],'twosided')),'symmetric'),1));
                OutputCeps = zeros(n,size(ifft(log(pwelch(outputs(1,:),[],[],'twosided')),'symmetric'),1));
                cepstrumcutoff = floor(size(ifft(log(pwelch(outputs(1,:),[],[],'twosided')),'symmetric'),1));
                weights = 1:1:cepstrumcutoff-1;
                for ii = 1:n
                    InputCeps(ii,:) = ifft(log(pwelch(inputs(ii,:),[],[],'twosided')),'symmetric');
                    OutputCeps(ii,:) = ifft(log(pwelch(outputs(ii,:),[],[],'twosided')),'symmetric');
                end
                %disp('Welch')
             else
                InputCeps = zeros(n,size(ifft(log(pmtm(inputs(1,:),'twosided')),'symmetric'),1));
                OutputCeps = zeros(n,size(ifft(log(pmtm(outputs(1,:),'twosided')),'symmetric'),1));
                cepstrumcutoff = floor(size(ifft(log(pmtm(outputs(1,:),'twosided')),'symmetric'),1));
                weights = 1:1:cepstrumcutoff-1;
                    for ii = 1:n
                    InputCeps(ii,:) = ifft(log(pmtm(inputs(ii,:),'twosided')),'symmetric');
                    OutputCeps(ii,:) = ifft(log(pmtm(outputs(ii,:),'twosided')),'symmetric');
                    end
                %disp('mtm')
             end
    
            for ii = 1:n
    
                for jj = 1:ii-1
    
                    DistExtended(ii,jj) = weights*(((OutputCeps(ii,2:cepstrumcutoff) - InputCeps(ii,2:cepstrumcutoff))' - (OutputCeps(jj,2:cepstrumcutoff) - InputCeps(jj,2:cepstrumcutoff))').^2);
                    DistExtended(jj,ii) = DistExtended(ii,jj);
                end
                %disp(['Size 2^' num2str(log2(N)) ' Repetition: ' num2str(r) '/' num2str(repetitions)  ' Extended Cepstrum: ' num2str(i) '/' num2str(n)])
                %disp(['Size ' num2str(T_1) ' Repetition: ' num2str(r) '/' num2str(repetitions)  ' Extended Cepstrum: ' num2str(i) '/' num2str(n)])
    
            end
    
            VectorExtended = squareform(DistExtended);
            Zextended = linkage(VectorExtended);
    
            %%
            clusters = K;
            cextended = cluster(Zextended,'maxclust',clusters);
            %timeperformance(r,4) = toc;
            AMI_score(rep) = AMI(true_labels ,cextended);
            
         case 'ML(true)'
            %%
            % data = Y_all_cell{rep};
            % u_all = u_all_cell{rep};
            N = size(data,3);
              % { 
            %u_all = u_all;
            % data = Y_all;
    
            %T=  window_size;
    
            % calculate theta_i with rls  
            Theta_rls = [];
            Sigma_rls = [];
            Phi_i_all = zeros(T-d,d,N);
            Y_i_all = zeros(T-d,N);
    
            for i = 1:N
    
                id_data = iddata(data(:,:,i),u_all(:,:,i),1/fs);
    
                [ theta_rls_i, Model_i, ~] = rfir_fmins_ms('DC', id_data, d); 
                Theta_rls = [Theta_rls theta_rls_i];
                Sigma_rls = [Sigma_rls Model_i.NoiseVariance];
    
                % save all input-output data 
                [Phi_i,Y_i] = data_reshape(id_data,d,nk,1);
                Phi_i_all(:,:,i) = Phi_i;
                Y_i_all(:,i) = Y_i;
    
            end
    
            ini_num = 20;
            log_lik_all_num = zeros(ini_num,1); 
            l_all_num = {};
            Theta_all_num = {};
            for mi = 1: ini_num
                mi
                %===========================================================================================
                %=========================        Initialize K, Pi, Theta, Sigma    ======================== 
    
                prob = zeros(K,1); % prob = [pi_1,...,pi_K]^T
                Theta = zeros(d,K); 
                Sigma = zeros(N,1);
    
                iter_max = 600; % the maximum number of iterations
                index = randperm(N); % choose K vectors from Theta_rls randomly as the Theta^0
                log_lik_all = zeros(iter_max,1);
                for k=1:K
                    Theta(:,k) = Theta_rls(:,index(k)); 
                    prob(k) = 1/K;  
                end
    
                for j=1:N  
                    Sigma(j) = Sigma_rls(j);
                end
    
                %Prob = [];
                l_all = [];
                R = {};
    
                %=++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
                %==========================   The EM algorithm    ==========================================
                %=++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
    
                for t = 1:iter_max
                    %===========================================================================================
                    %=========================   The E-step     ================================================
                    lik = zeros(N,K);
                        r = zeros(N,K);  
                        for j=1:N
                                for k=1:K
                                    r(j,k) = log(prob(k)) + logmvnpdf(Y_i_all(:,j),Phi_i_all(:,:,j)*Theta(:,k),Sigma(j)*eye(T-d));                
                                end
                                r(j,:) = exp(r(j,:) -max(r(j,:) ));
                                r(j,:) = r(j,:)/sum(r(j,:));
                        end 
    
     
                    R = [R {r}];
                    %===========================================================================================
                    %=========================   The M-step     ================================================
                    % update pi_j, j=1,...,K. with eq.(12)
                    rk = sum(r,1); 
                    prob = rk'/N; %prob denotes pi
    
                    %Prob = [Prob prob];
                    % calculate theta_j, j=1,...,K. with eq.(13)
                    for k=1:K
                        temp1 = zeros(d,d,N);
                        temp2 = zeros(d,1,N);
                        for j=1:N     
                            temp1(:,:,j) = r(j,k)*Phi_i_all(:,:,j)'*Phi_i_all(:,:,j)/Sigma(j);
                            temp2(:,:,j) = r(j,k)*Phi_i_all(:,:,j)'*Y_i_all(:,j)/Sigma(j);                       
                        end
                        try
                            Theta(:,k) = sum(temp1,3)\sum(temp2,3);
                        catch
                            Theta(:,k) = (sum(temp1,3)+1e-4*eye(d))\sum(temp2,3);
                        end
    
                    end
    
                    % update sigma_j, j=1,...,N. with eq.(14)
                    for j=1:N
                       temp_sigma = zeros(K,1);
                       for k=1:K
                            temp_sigma(k) = r(j,k)*norm(Y_i_all(:,j)-Phi_i_all(:,:,j)*Theta(:,k))^2;
                       end
    
                       Sigma(j) = sum(temp_sigma)/(T-d);
    
                    end
    
                    % calculate likelihood
                    lik_new = zeros(N,K);
                    temp3 = zeros(N,K);
                    log_lik = 0;
                    for j=1:N            
                        for k=1:K       
                            lik_new(j,k) = mvnpdf(Y_i_all(:,j),Phi_i_all(:,:,j)*Theta(:,k),Sigma(j)*eye(T-d));
                            temp3(j,k) = prob(k)*lik_new(j,k);
                        end            
                        log_lik = log_lik + log( sum(temp3(j,:),2) );
    
                    end  
    
                    log_lik_all(t) = log_lik;
    
                    if t>1
                        if abs( (log_lik_all(t)-log_lik_all(t-1))/log_lik_all(t) ) <= sqrt(eps) % && iter >= miniter
                            fprintf('Algorithm converged at iteration:\n')
                            disp(t)
                            break
                        end
                    end
    
                    % update l_j, j=1,...,N. with eq.(11)
                    l = zeros(N,1);        
                    for j=1:N
                        [max_temp,ind_cluster]=max(r(j,:)); 
                        l(j)=ind_cluster; 
                    end    
                    l_all = [l_all l];
    
                end
                log_lik_all_num(mi) =  log_lik_all(t);
                l_all_num = [l_all_num {l_all}]; 
                Theta_all_num = [Theta_all_num {Theta}]; 
            end
    
            [~,index] = max(log_lik_all_num);
            l_all = l_all_num{1,index};  
            AMI_score(rep)  = AMI(true_labels ,l_all(:,end)) ;
            
         case 'ML(BIC)'
             
            % data = Y_all_cell{rep};
            % u_all = u_all_cell{rep};
            N = size(data,3);
              % { 
            %u_all = u_all;
            % data = Y_all;
    
            %T=  window_size; 
            % calculate theta_i with rls  
            Theta_rls = [];
            Sigma_rls = [];
            Phi_i_all = zeros(T-d,d,N);
            Y_i_all = zeros(T-d,N);
    
            for i = 1:N
    
                id_data = iddata(data(:,:,i),u_all(:,:,i),1/fs);
    
                [ theta_rls_i, Model_i, ~] = rfir_fmins_ms('DC', id_data, d); 
                Theta_rls = [Theta_rls theta_rls_i];
                Sigma_rls = [Sigma_rls Model_i.NoiseVariance];
    
                % save all input-output data 
                [Phi_i,Y_i] = data_reshape(id_data,d,nk,1);
                Phi_i_all(:,:,i) = Phi_i;
                Y_i_all(:,i) = Y_i;
    
            end
            %criteria_num = 20;
            criteria_num = N; %min(criteria_num,N); %K<=N
            log_lik_criteria_num = zeros(criteria_num,1);
            criteria_value = zeros(criteria_num,1);
            l_all_temp = {};
            Theta_all_temp = {};
            ini_num = 20;
    
            for mk = 1: criteria_num
                mk
                log_lik_all_num = zeros(ini_num,1); 
                l_all_num = {};
                Theta_all_num = {};
                for mi = 1: ini_num
                    %===========================================================================================
                    %=========================        Initialize K, Pi, Theta, Sigma    ======================== 
                    %K = 8; % the number of clusters, which is fixed
                    K = mk;
                    prob = zeros(K,1); % prob = [pi_1,...,pi_K]^T
                    Theta = zeros(d,K); 
                    Sigma = zeros(N,1);
    
                    iter_max = 600; % the maximum number of iterations
                    index = randperm(N); % choose K vectors from Theta_rls randomly as the Theta^0
                    log_lik_all = zeros(iter_max,1);
                    for k=1:K
                        Theta(:,k) = Theta_rls(:,index(k)); 
                        prob(k) = 1/K;  
                    end
    
                    for j=1:N  
                        Sigma(j) = Sigma_rls(j);
                    end
    
                    %Prob = [];
                    l_all = [];
                    R = {};
    
                    %=++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
                    %==========================   The EM algorithm    ==========================================
                    %=++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
    
                    for t = 1:iter_max
                        %===========================================================================================
                        %=========================   The E-step     ================================================
                        lik = zeros(N,K);
    
                        r = zeros(N,K);  
                        for j=1:N
                                for k=1:K
                                    r(j,k) = log(prob(k)) + logmvnpdf(Y_i_all(:,j),Phi_i_all(:,:,j)*Theta(:,k),Sigma(j)*eye(T-d));                
                                end
                                r(j,:) = exp(r(j,:) -max(r(j,:) ));
                                r(j,:) = r(j,:)/sum(r(j,:));
                        end 
                        temp_r = sum(r,1);
                        if any(temp_r==0)
                                r_temp=r+sqrt(eps);     
                            for j=1:N                    
                                    r(j,:) = r_temp(j,:)/sum(r_temp(j,:));
                            end 
    
                        end  
     
                        R = [R {r}];
                        %===========================================================================================
                        %=========================   The M-step     ================================================
                        % update pi_j, j=1,...,K. with eq.(12)
                        rk = sum(r,1); 
                        prob = rk'/N; %prob denotes pi
    
                        %Prob = [Prob prob];
                        % calculate theta_j, j=1,...,K. with eq.(13)
                        for k=1:K
                            temp1 = zeros(d,d,N);
                            temp2 = zeros(d,1,N);
                            for j=1:N     
                                temp1(:,:,j) = r(j,k)*Phi_i_all(:,:,j)'*Phi_i_all(:,:,j)/Sigma(j);
                                temp2(:,:,j) = r(j,k)*Phi_i_all(:,:,j)'*Y_i_all(:,j)/Sigma(j);                       
                            end
     
    
                        end
                        sigma_old = Sigma;
                        % update sigma_j, j=1,...,N. with eq.(14)
                        for j=1:N
                           temp_sigma = zeros(K,1);
                           for k=1:K
                                temp_sigma(k) = r(j,k)*norm(Y_i_all(:,j)-Phi_i_all(:,:,j)*Theta(:,k))^2;
                           end
    
                           Sigma(j) = sum(temp_sigma)/(T-d);
    
                        end
    
                        % calculate likelihood
                        lik_new = zeros(N,K); 
                        temp3 = zeros(N,K);
                        log_lik = 0;
                        for j=1:N            
                            for k=1:K       
                                try 
                                   lik_new(j,k) = mvnpdf(Y_i_all(:,j),Phi_i_all(:,:,j)*Theta(:,k),Sigma(j)*eye(T-d));
                                catch
                                   sigma_old
                                   r
                                   Theta
                                   Sigma
                                end
                                temp3(j,k) = prob(k)*lik_new(j,k);
                            end            
                            log_lik = log_lik + log( sum(temp3(j,:),2) );
    
                        end  
    
                        log_lik_all(t) = log_lik;
    
                        %if t>1
                        if t>50
                            if abs( (log_lik_all(t)-log_lik_all(t-1))/log_lik_all(t) ) <= sqrt(eps) % && iter >= miniter
                                fprintf('Algorithm converged at iteration:\n')
                                disp(t)
                                break
                            end
                        end
    
                        % update l_j, j=1,...,N. with eq.(11)
                        l = zeros(N,1);        
                        for j=1:N
                            [max_temp,ind_cluster]=max(r(j,:)); 
                            l(j)=ind_cluster; 
                        end    
                        l_all = [l_all l];
    
                    end
                    log_lik_all_num(mi) =  log_lik_all(t);
                    l_all_num = [l_all_num {l_all}]; 
                    Theta_all_num = [Theta_all_num {Theta}]; 
                end
    
                [~,index] = max(log_lik_all_num);
                l_all = l_all_num{1,index};
                Theta_all = Theta_all_num{1,index};
                log_lik_criteria_num(mk) = log_lik_all_num(index);
                l_all_temp = [l_all_temp {l_all}];
                Theta_all_temp = [Theta_all_temp {Theta_all}];
    
                switch criteria
                    case 'AIC'  
                        criteria_value(mk) = -2*log_lik_criteria_num(mk) + 2*(mk-1+mk*d+N);    %2*(1+N+mk*3+mk*d+N);
                        %[~, index] = min(AIC_value);
                        %l_all = l_all_temp{1,index};
    
                    case 'BIC'
                        criteria_value(mk) = -2*log_lik_criteria_num(mk) + log(N)*(mk-1+mk*d+N) ;  % log(N)*(1+N+mk*3+mk*d+N);
                        %[~, index] = min(BIC_value);
                        %l_all = l_all_temp{1,index};
                end         
    
            end 
    
            [~, index] = min(criteria_value);
            l_all = l_all_temp{1,index};
             AMI_score(rep)  = AMI(true_labels ,l_all(:,end))  ;
             
         case 'SFMM'
            % data = Y_all_cell{rep};
            % u_all = u_all_cell{rep};
            N = size(data,3);
 
             K_max = N;
              % { 
 
    
            %T=window_size; 
    
            % --------------------------------------------
            % Initialise Gamma_0 
            % --------------------------------------------
    
            a_c = 1;
            b_c = 1;
    
            
            a_sigma = 1;
            b_sigma = 1;
            
            %a_alpha=1;
            %b_alpha=1;
            
            a_e = 0.1;
            b_e = 10;
            %a_e = 1;
            %b_e = 1;
    
            step_e = 0.02; %0.05;
            step_lambda = 0.02;
            step_rho = 0.02;
    
            % --------------------------------------------
            % initialise alpha: dpmm
            % initialise e0: sfmm
            % --------------------------------------------   
            %alpha = gamrnd(a_alpha, 1/b_alpha);
            e0 = gamrnd(a_e, 1/(b_e*K_max));
    
    
            % --------------------------------------------
            % initialise pi(K dimentions): dpmm 
            % initialise pi(K_max dimentions): sfmm 
            % --------------------------------------------
                prob0 = e0*ones(1,K_max);
                pi0 = drchrnd(prob0,1);
    
            % --------------------------------------------
            % initialise l_i, i=1,...,N. 
            % Ns(K dimentions): dpmm 
            % Ns(K_max dimentions): sfmm
            % --------------------------------------------    
            l = zeros(N,1);
            %Ns = zeros(K,1); 
            Ns = zeros(K_max,1); 
            for i=1:N 
               [~,select] = max( mnrnd(1,pi0) );  
               l(i) = select; 
               Ns(select) = Ns(select)+1;
            end
    
    %         % relabel l_i, 
    %         l_ini = l;
    %         for j=1:K_pi   
    %             if Ns(j)==0
    %                l(l_ini>=j) = l(l_ini>=j)-1;
    %                K = K-1;
    %             end
    %         end
    %         Ns = Ns(Ns~=0);
    
            %fprintf('Initial number of cluster: '), disp(K)
            %fprintf('Initial labels: '), disp(l')      
    
    
            % -------------------------------------------------
            % initialise eta_k, theta_k, k=1,...,K.  :  dpmm
            % initialise eta_k, theta_k, k=1,...,K_max : sfmm
            % -------------------------------------------------
            %Theta = zeros(d,K);
            Theta = zeros(d,K_max);
            Psi = {}; 
    
            %for k=1:K
            for k=1:K_max
    
                Ps = zeros(d,d); 
                switch kernel_class{1}          
                    case 'DC' 
                         scale_c = 1/gamrnd(a_c,1/b_c); 
                         lambda = rand;
                         rho = -1+2*rand;
                         hyper = [lambda, rho, log(scale_c)];
                         for dk = 1:d
                             for dj = 1:d
                                 Ps(dk,dj) = abs(hyper(1))^((dk+dj)/2)*hyper(2)^(abs(dk-dj)) ;
                             end
                         end
    
                    case 'TC' 
                        scale_c = 1/gamrnd(a_c,1/b_c); 
                        lambda = rand;
                        hyper = [lambda, log(scale_c)];
                        t_tc=abs(hyper(1)).^(1:d); %exp(-beta*[1:nb])
                        for dk=1:d
                            for dj=1:d
                                Ps(dk,dj) =min(t_tc(dk),t_tc(dj));
                            end
                        end         
    
                    case 'SS' 
                        scale_c = 1/gamrnd(a_c,1/b_c); 
                        lambda = rand;
                        hyper = [lambda, log(scale_c)];
                        t_ss=abs(hyper(1)).^(1:d);%exp(-beta*[1:nb])
                        for dk=1:d
                            for dj=1:d
                                Ps(dk,dj) = t_ss(dk)*t_ss(dj)*min(t_ss(dk),t_ss(dj))/2-min(t_ss(dk),t_ss(dj))^3/6;
                            end
                        end
                end     
    
                try 
                    Ls = chol(Ps)'* sqrt(exp(hyper(end)));
    
                catch
                    Ls = chol(Ps + 1e-4*eye(d))'* sqrt(exp(hyper(end)));
    
                end         
    
                Psi(:,:,k) = {hyper};
                theta_k = Ls * mvnrnd(zeros(d,1),eye(d))';
                Theta(:, k) = theta_k;             
    
            end 
    
            % --------------------------------------------
            % initialise sigma_i^2, i=1,...,N. 
            % --------------------------------------------  
    
            Sigma = zeros(N,1);
            for i=1:N  
                Sigma(i) = 1/gamrnd(a_sigma,1/b_sigma);           
            end   
    
            % -------------------------------------------- 
            % Bayesian inference for DPLRMM
            % --------------------------------------------
    
             %[paramspi, paramsl, paramsTheta, paramsSigma, paramsPsi] = Bayesian_Inference_sfmm_update(data,u_all,kernel_class, d, N,T,num_iters, nk, Ns, K_max, e0, l, Psi, Theta, Sigma, a_sigma, b_sigma, a_c,b_c, a_e, b_e, step_e, step_lambda,step_rho,pi0,burn_in);    
      
            [paramspi, paramsl, paramsTheta, paramsSigma, paramsPsi] = Bayesian_Inference_sfmm_update(data,u_all,kernel_class, d, N,T,num_iters, nk, Ns, K_max, e0, l, Psi, Theta, Sigma, a_sigma, b_sigma, a_c,b_c, a_e, b_e, step_e, step_lambda,step_rho,pi0,burn_in);    
             [para_temp] = bdpmm_summary_final(true_labels,N,K,d,zeros(d,1),paramsl,zeros(d,1),1,burn_in)
            %save('sfmm_label','paramsl')
            params_mc(rep).para_temp = para_temp;
     end

end

switch method{1}  
    case 'RLS-K'
        %save('AMI_rls','ami_rls')
	save('AMI_rls_new','ami_rls')

    case 'LS-K'
        save('AMI_ls','ami_ls')

    case 'ECD'
        save('AMI_ecd','AMI_score')

    case 'BDPMM'
        save('params_bdpmm','params_mc')

    case 'SFMM'
        save('params_sfmm','params_mc')

    case 'ML(true)'
        save('AMI_mltrue','AMI_score')

    case 'ML(BIC)'
        save('AMI_mlbic','AMI_score')

end

delete(gcp('nocreate'));
