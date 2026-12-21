% compute eletrode responses during specific events
%
% required parameters for 'op' struct: sub
%


function [resp, op_out] = response_types_stutdbs(op)

% field_default('op','resp_signal','hg'); 
field_default('op','baseline_method','subtract_then_divide'); % options: 'divide_then_subtract','subtract'
field_default('op','max_timecourse_base_ratio',50); % in each trial, if ratio of timecourse avg to baseline is higher than this, exclude the trial

paths = setpaths_dbs_learn(op); % get subject-specific filepaths

% % % %% load data 
% % % load(wavpow_filename,'D_wavpow')
    
%% speech_events-synced responses
% % % % chan = D_wavpow.label';
% % % % resp = table(chan);

cfg = []; 
cfg.event_types = {'sld_repetition','prolongation','typical_disfluency','disfluency_resolution','error','slowing','distortion','word','syl','speech_epoch'}; % event types to get synced responses for
cfg.sync_window_sec = [2 2]; 
cfg.resptab_out_varname = 'speech'; % name of event-synced responses variable to add to resp table
cfg.concat_multi_runs = 1;
    cfg.sub =op.sub;
    cfg.ses = op.ses; 
    cfg.runs = paths.runs; 
    cfg.sync = paths.sync_ses; 
    cfg.events_files_dir = paths.annot; 
    cfg.events_files_suffix = '_video-gopro_annot-speech_sync.xlsx'; 
    cfg.ephys_dir = paths.fieldtrip;
    cfg.ephys_suffix = ['ft-',op.resp_signal,'.mat'];
    cfg.ephys_varname = 'D_wavpow'; 
cfg.baseline_source = op.baseline_source; %%% do baselining for these events using baselines from the preceding trial baseline, with the same baselining methods/parameters
    cfg.baseline_method = op.baseline_method;
    cfg.max_timecourse_base_ratio = op.max_timecourse_base_ratio;
[resp, ~, cfg_out] = event_synced_responses(table, [], [], cfg) ; 


%% cleanup
% % resp.sub = cellstr(repmat(op.sub, nchans, 1));
% % resp = movevars(resp,{'base','timecourse','stim','prep','speech'},'After','HCPMMP1_weight_2');
% % resp = movevars(resp,{'sub','chan','HCPMMP1_label_1'},'Before',1);

% right DBS was not recorded during the SEQ task in these subjects but remained in the channels  table - remove these chans if they're present
resp = resp(~contains(resp.chan,'dbs_R'),:);

op.runs = cfg_out.runs; 
op.paths = paths; 
op_out = op; 

end


