%%% run processing steps required to get canonical freq band responses from reref'd fieldtrip data...
%%% .... from Herrington lab subjs
%
% requirements for all sessions before running this batch script:
%   -fieldtrip files available in paths.fieldtrip
%   -manual artifacts file saved - use annotate_manual_ephys_artifacts.m
%   -repos on path: ieeg_ft_funcs_am

clear; clc

% % % % % % % % % % % % % % % % op.threshold_method = 'EF';
% % % % % % % % % % % % % % % % % op.threshold_method = 'simple_thresh';

% % % % op.skip_to_automatic_artifact_detection = 0; % if true, load pre-made wavpow fieldtrip files, and skip all steps before threshold-based artifact detection

% op.rereference_method = 'none';
% op.rereference_method = 'CTAR';
% op.rereference_method = 'CMR'; % common median... bml_rereference supports this but doesn't list it at the top of the function

% % % % % % % % % % % % % % % % % op.rereference_method_by_eltype = ...
% % % % % % % % % % % % % % % % %     {'ecog',    'CMR';...
% % % % % % % % % % % % % % % % %     'dbs',     '8chan_dbs_laplacian'};

% % % % % % % % % % % % % % % % op.reref_extreme_trim_percent = 50; % during referencing, percentage of 'extreme' channels in group to trim 

freq_bands_to_extract = {'theta','beta','hg'}; 
% freq_bands_to_extract = {'beta'}; 
% freq_bands_to_extract = {'hg'}; 



% define the frequency bands to analyze and how to do automated artifact detection
freqdef(1) = struct( ...
    'name',               'theta', ...
    'wav_freq_min',       4, ...
    'wav_freq_max',       8, ...
    'n_wav_freqs',        8, ...
    'wav_width',          6, ...
    'env_bin_size',       1, ... % 1 in smsl... time-bin width used to compute the broadband amplitude envelope during automatic artifact detection
    'env_mult_factor',    1, ...
    'th_fix_min',         inf, ...    % 6 in smsl
    'th_fix_max',         inf, ... % 12.5 in smsl
    'th_factor_std_low',  2, ...   % 1 in smsl
    'th_factor_std_high', 3 ...   % 2 in smsl
    );


freqdef(2) = struct( ...
    'name',               'beta', ...
    'wav_freq_min',       12.5, ...
    'wav_freq_max',       30, ...
    'n_wav_freqs',        8, ...
    'wav_width',          7, ...
    'env_bin_size',       1, ...
    'env_mult_factor',    1, ...
    'th_fix_min',         inf, ...    % 6 in smsl
    'th_fix_max',         inf, ... % 12.5 in smsl
    'th_factor_std_low',  2, ...   % 1 in smsl
    'th_factor_std_high', 3 ...   % 2 in smsl
    );

freqdef(3) = struct( ...
    'name',               'hg', ...
    'wav_freq_min',       70, ...
    'wav_freq_max',       115, ... % reduced from 150 because nyquist at 250hz is 125hz
    'n_wav_freqs',        8, ...
    'wav_width',          9, ...
    'env_bin_size',       1, ...
    'env_mult_factor',    1, ...
    'th_fix_min',         inf, ... % 4 in smsl
    'th_fix_max',         inf, ... % 8 in smsl
    'th_factor_std_low',  2, ...   % 2 in smsl
    'th_factor_std_high', 3 ...   % 3 in smsl
    );

freqband_params = struct2table(freqdef);
    freqband_params.Properties.RowNames =  freqband_params.name;
    freqband_params = freqband_params(freq_bands_to_extract,:); % keep only the bands specified by freq_bands_to_extract
    nbands = height(freqband_params);
    freqband_params.electrode_type = repmat({'*'},nbands,1);
    freqband_params.th_consolidation = repmat(3,nbands,1);      % Minimum gap in sec between thresh crossingson a chan before combining artifact windows
    freqband_params.th_frac_coverage = repmat(0.9,nbands,1);      % count channel as bad if this prptn of samples is bad; use high value because we have so few dbs channels 
    freqband_params.th_conn_low = nan(nbands,1);                  % not using 'connectors', so irrelevant for postop recordings
    freqband_params.th_conn_high = nan(nbands,1);   % not using 'connectors', so irrelevant for postop recordings




% % % % % % % % ? not used ? 
% % % % % % % op.time_buffer_before_epoch_trial_start = 1; % time buffer in sec before visual onset; ?? gets used in redefine_trial ??

subseslist ={...
     'sap022','stut';...
     };

sub_ses_tab = table(subseslist(:,1),subseslist(:,2),'VariableNames',{'sub','ses'}); 

nses = height(sub_ses_tab);

% % % % % % % % % % % % % % % op.rereference_method_by_eltype = cell2table(op.rereference_method_by_eltype,... % format into table
% % % % % % % % % % % % % % %     'VariableNames',{'el_type','reref_method'},'RowNames',op.rereference_method_by_eltype(:,1)); 

for ises = 1:nses
    clear cfg op.sub D manual_artifact_table D_notch D_wavpow
    op.sub = sub_ses_tab.sub{ises};
    op.ses = sub_ses_tab.ses{ises}; 
    
    paths = setpaths_dbs_learn(op); % get subject-specific paths

    % make list of all unprocessed fieldtrip files in the session dir
    % ...... unlike BML fieldtrip, these files are already rereferenced, not raw
    ft_suffix_to_find = '_ft-ref.mat';
    ftref_files_this_ses = {dir(fullfile(paths.fieldtrip, ['*',ft_suffix_to_find])).name}'
    nfiles_this_ses = length(ftref_files_this_ses);

    for ifile = 1:nfiles_this_ses
        thisreffile = ftref_files_this_ses{ifile}; 
    
        close all force
        % % % % % % % % % % % % load fieldtrip raw and select ephys channels
        % % % % % % % % % % % electrodes = bml_annot_read_tsv(paths.electrodes); 
    
        % % % % % if ~op.skip_to_automatic_artifact_detection % do all pipeline steps; don't skip to artifact detection



            ftref_fullpath = fullfile(paths.fieldtrip, thisreffile); 
            load(ftref_fullpath, 'D')
        
   %        add electrodes info around here if available.... need to handle different num chans from sense vs survey

            %  dbslearn should only have dbs chans already
            cfg=[];
            % cfg.channel={'ecog_*','dbs_L*'};
            % D_sel = ft_selectdata(cfg,D);
        
        
            %% filtering
            % load manual artifact - generated by annotate_manual_ephys_artifacts.m
            %%%% if it hasn't been created yet, skip this file
            manual_artifact_table_filename = strrep(ftref_fullpath,ft_suffix_to_find,'_artifact-manual.tsv');
            if ~exist(manual_artifact_table_filename,'file')
                fprintf(['    No manual artifact table file found for ',ftref_fullpath, '.... skipping \n'])
                continue
            end
            manual_artifact_table = readtable(manual_artifact_table_filename,'FileType','text','Delimiter','tab'); 
        
            % apply manual artifact mask, run cleaning script, highpass filter
            cfg = []; 
            cfg.add_mask = true; % use manual artifact mask
            cfg.mask_table = manual_artifact_table; 
            D_hpf_cleaned = hpf_and_instantaneous_artifact_mask(D,cfg);
        
            fprintf(['\n Notch filtering subject ',op.sub,'\n'])
            cfg = [];
            [D_notch, cfg_notch] = notch_harmonics_filter(D_hpf_cleaned,cfg);
            % % % % save(strrep(ftref_fullpath,'ref.mat','ref-notch.mat'),'D_notch','cfg_notch')
        
    
          % % % % % % % %% rereferencing - save output
          % % % % % % %   elc_to_reref = electrodes(ismember(electrodes.name,D_sel.label),:);
          % % % % % % % 
          % % % % % % %   % first mask zeroes with nans so they don't affect other channels during rereferencing
          % % % % % % %   cfg = [];
          % % % % % % %   cfg.annot = manual_artifact_table; % set manual artifacts to nan
          % % % % % % %   cfg.complete_trial = false; % full run data, so can't mask individual trials
          % % % % % % %   cfg.value = NaN; 
          % % % % % % %   cfg.label_colname = 'label';
          % % % % % % %   D_notch_nanmask = bml_mask(cfg, D_notch); 
          % % % % % % % 
          % % % % % % % 
          % % % % % % %   % do rereferencing for each electrode type
          % % % % % % %   reftypes = op.rereference_method_by_eltype; 
          % % % % % % % 
          % % % % % % %   for i_eltype = 1:height(reftypes)
          % % % % % % %        elc_to_reref_type = elc_to_reref(contains(elc_to_reref.name,reftypes.el_type),:);
          % % % % % % % 
          % % % % % % %       cfg_ref = [];
          % % % % % % %       cfg_ref.label = elc_to_reref.name;
          % % % % % % %       cfg_ref.group = elc_to_reref.connector;
          % % % % % % %       cfg_ref.method = reftypes.reref_method{i_eltype}; 
          % % % % % % %       cfg_ref.percent = op.reref_extreme_trim_percent; 
          % % % % % % %       cfg.channel={[reftypes.el_type{i_eltype},'*']};
          % % % % % % %       D_ref_temp = bml_rereference_adapted(cfg_ref,D_notch_nanmask); 
          % % % % % % % 
          % % % % % % %       if i_eltype == 1
          % % % % % % %           D_ref = D_ref_temp; clear D_ref_temp
          % % % % % % %       elseif i_eltype > 1
          % % % % % % %           cfg = []; 
          % % % % % % %           D_ref = ft_appenddata(cfg, D_ref_temp); % combine this eltype with all-types struct
          % % % % % % %       end
          % % % % % % %   end
          % % % % % % % 
          % % % % % % %   % add mapping back to original electrode labels, then save
          % % % % % % %   D_ref = reref_chan_to_electrode_label(D_ref); 
          % % % % % % %   save([paths.ft_file_prefix,'raw-filt_ar-',op.art_crit,'_ref'],'D_ref','cfg_ref')
        %%
    
    
    
        % % % end 
    
    %% get spectral power timecourses
    %     ....... or load them if they are already created and if op.skip_to_automatic_artifact_detection==true
        
        for iband = 1:nbands
            thisband = freq_bands_to_extract{iband};
            wavpow_no_thresh_savename = strrep(ftref_fullpath,'ref.mat',[thisband,'_no-thresh-mask']);
            % % % % % % % % % % % % % % % % % % % % % % % switch thisband
            % % % % % % % % % % % % % % % % % % % % % % %     case 'beta'
            % % % % % % % % % % % % % % % % % % % % % % %         paramcode = 'F';
            % % % % % % % % % % % % % % % % % % % % % % %     case 'hg'
            % % % % % % % % % % % % % % % % % % % % % % %         paramcode = 'E';
            % % % % % % % % % % % % % % % % % % % % % % % end
        
        
        
        
            %%%%%%%%%%%%%%%%%%%%%%%%%   LOAD OR COMPUTE WAV POWER TIMECOURSES   %%%%%%%%%%%%%%%%%%%%%%%%%
            % % % % % % % % % % % % % % % % % % %%% using 'param' as a hack to maintain compatibility w/ Triplet and backward compatibility:  ...
            % % % % % % % % % % % % % % % % % % ........ - load artifact parameters, but set all chantypes to have same params
            % % % % % % % % % % % % % % % % % % % % % % % % % artparam = bml_annot_read_tsv([paths.code_analysis, filesep, 'P08_artifact_criteria_',paramcode,...
            % % % % % % % % % % % % % % % % % % % % % % % % %     filesep, 'artifact_',paramcode,'_params.tsv']);
            % % % % % % % % % % % % % % % % % % % % % % % % %     artparam = artparam(1,:); 
            % % % % % % % % % % % % % % % % % % % % % % % % %     artparam.name{1} = 'all';
            % % % % % % % % % % % % % % % % % % % % % % % % %     artparam.electrode_type{1} = '*'; % include all elc types
        
            % % % if ~op.skip_to_automatic_artifact_detection % compute wavpow timecourse, save over prior version if it exists
                cfg_wavpow = []; 
                cfg_wavpow.param = freqband_params(thisband,:); % parameters for extracting this freq band  
                D_wavpow_no_thresh_mask = multifreq_avg_power(cfg_wavpow, D_notch); % get power in band of interest
                cfg_wavpow.thisband = thisband; 







                % TH lab - if we are loading electrode table, we may want to include some step like this to re-connect ft wavpow table to elc info (esp because using reref'd chans)
                % D_wavpow_no_thresh_mask = reref_chan_to_electrode_label(D_wavpow_no_thresh_mask); % add mapping from chans back to electrode labels





            % % % % % %     save(wavpow_no_thresh_savename,'D_wavpow_no_thresh_mask','cfg_wavpow')
            % % % % % % 
            % % % % % % % option below assumes that prior steps have already been run and that we don't want to rerun them
            % % % % % % %     the prior steps take a long time, so the purpose of this option is to quickly try out different thresh artifact parameters
            % % % % % % ......... without having to rerun the exact same filter/ref/wavpow steps              
            % % % % % % elseif op.skip_to_automatic_artifact_detection
            % % % % % %     load(wavpow_no_thresh_savename,'D_wavpow_no_thresh_mask','cfg_wavpow')   

            % % % end
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        
        
        
        
        
            %%%%%%%%%%%%%%%%%%%%% COMPUTE THRESHOLD-BASED ARTIFACT MASK %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %    save threshold artifact mask in same format and location as artifact manual (separate file from manual mask)
            %    set timepoints in wavpow that this mask finds to nan
        
            cfg_thresh_art = []; 
            cfg_thresh_art.out_freq = 125; 
            cfg_thresh_art.freqband = thisband; 
            % % % % % % % % % % % % % % % cfg_thresh_art.threshold_method = op.threshold_method; 
            cfg_thresh_art.sub = op.sub; 
            % % % % % % % % % cfg_thresh_art.electrodes = electrodes; 
            cfg_thresh_art.artparam = cfg_wavpow.param;    
            [D_wavpow, thresh_artifact_table, cfg_thresh_art_out] = apply_threshold_artifact_mask(D_wavpow_no_thresh_mask,cfg_thresh_art);
        
            % expand mask
            cfg_expand_art = [];
            cfg_expand_art.win_buffer_sample = 100;
            D_wavpow = expand_artifact_mask(D_wavpow, cfg_expand_art);
            % key thing to look at: what does hg and beta power look like on the edges of artifact windows? 
        
            art_thresh_table_savename = strrep(ftref_fullpath,'ref.mat',['artifacts-', thisband,'.tsv']);
            % % % % writetable(thresh_artifact_table, art_thresh_table_savename, 'delimiter','\t', 'FileType','text'); % save threshold-based artifact mask
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        
    
    
            % save wavpow for this band after applying the threshold-based back 
            wavpow_savename = strrep(ftref_fullpath,'ref.mat', [thisband,'.mat']);
            save(wavpow_savename,'D_wavpow','op','cfg_wavpow','thresh_artifact_table','cfg_thresh_art')
    
        end
    end

end



function [D_wavpow, thresh_artifact_table, cfg_thresh_art_out] = apply_threshold_artifact_mask(D_in,cfg_thresh_art_in)
    cfg_thresh_art_out = cfg_thresh_art_in; 
    % % % % % % % % % % % % switch cfg_thresh_art_in.threshold_method
            % % % % % % % % % % % % % % % % % % % case 'EF' % BML artifact detection method
            % % % % % % % % % % % % % % % % % % %     switch cfg_thresh_art_in.freqband
            % % % % % % % % % % % % % % % % % % %         case 'beta'
            % % % % % % % % % % % % % % % % % % %             cfg_thresh_art_out.paramcode = 'F';
            % % % % % % % % % % % % % % % % % % %         case 'hg'
            % % % % % % % % % % % % % % % % % % %             cfg_thresh_art_out.paramcode = 'E';
            % % % % % % % % % % % % % % % % % % %     end

                [D_wavpow, thresh_artifact_table] = P08A09_detect_artifact(D_in,cfg_thresh_art_in);
            % % % % % % % % % % % % % % case 'simple_thresh' %%% simplified threshold method - just look for timepoints above a certain threshold - not implemented yet
            % % % % % % % % % % % % % %     cfg_thresh_art_out.paramcode = 'simple_thresh';
            % % % % % % % % % % % % % %     cfg = []; cfg.threshold = 2;
            % % % % % % % % % % % % % %     [D_wavpow, ~] = threshold_artifact_detection(D_in, cfg);
     % % % end
        
end
 