% get response types from each subject then compile into a single table

clear
paths = setpaths_dbs_learn(); 

% params
subject_list_filename = [paths.task, filesep, 'daf-subs-master.xlsx']; 

freq_bands_to_analyze = {'theta','beta','hg'}; 
% freq_bands_to_analyze = {'beta'}; 
% freq_bands_to_analyze = {'hg'}; 

op.max_timecourse_base_ratio = 10; 

op.baseline_method = 'subtract_then_divide'; % options: 'divide_then_subtract','subtract'

%% set up session list

subseslist ={...
    'sap022','stut';...
    };

%%
sub_ses_tab = table(subseslist(:,1),subseslist(:,2),'VariableNames',{'sub','ses'}); 
nses = height(sub_ses_tab);
nbands = length(freq_bands_to_analyze);
for iband = 1:nbands % run full analysis, compile subjects, save results for all signals of interest
    op.resp_signal = freq_bands_to_analyze{iband}; 


    % run response type analysis on each session individually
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
            ftref_fullpath = fullfile(paths.fieldtrip, thisreffile);
            wavpow_filename = strrep(ftref_fullpath,'ref.mat', [op.resp_signal,'.mat']);
        
            [resp, op] = response_types_stutdbs(wavpow_filename,op);
            subs.speech{isub} = op.speech; % add speech_events table for this subject to the subject table
            subs.paths{isub} = op.paths; 
            subs.paths{isub}.resp =  [paths.results, filesep, op.sub '_responses_' op.resp_signal, '.mat']; 
            save(subs.paths{isub}.resp, 'trials','resp','op'); clear resp


        end


    end

    % compiled_responses_filepath = [paths.groupanalysis, filesep, 'resp_all_ses_', op.resp_signal];     
    % % combine responses from all subjects into one table
    % fprintf(['Compiling response tables (good elcs only) in %s \n'], compiled_responses_filepath);
    % resp_all = table; 
    % for isub = 1:nsubs
    %     op.sub = subs.sub{isub};
    %     load(subs.paths{isub}.resp,'resp','trials','op')
    %     resp_all = [resp_all; resp(~resp.bad_elc,:)];
    %     subs.trials{isub} = trials; 
    % end
    % 
    % resp = resp_all; clear resp_all; op = rmfield(op,'sub'); 
    % save(compiled_responses_filepath, 'resp','subs','op')
    % fprintf(['Saved all-subject response table (good elcs only) in %s \n'], compiled_responses_filepath);

end

cd(paths.results)


