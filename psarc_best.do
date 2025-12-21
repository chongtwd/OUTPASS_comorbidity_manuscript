#delimit ;
clear all ;

* specify input variables ;
local df Z:/OUTPASS/Projects/David_Chong/data_clean/OUTPASS_baseline_comorb_treat_response_cleaned.dta ;
local ts 0 3 6 12 ;
local min_k 2 ;
local max_k 3 ;
local min_d 1 ;
local max_d 3 ;
local dep psarc_swol* psarc_tend* psarc_phys_global* psarc_pat_global*;
local cnorm_mins 0 0 0 0;
local cnorm_maxs 80 80 10 10;

local output_dir Z:/OUTPASS/Projects/David_Chong/outputs/gbtm ;

* start logging ;
log using `output_dir'/run.log, replace ;

* load dataset ;
use `df' ;

* generate time series for traj analysis ;
foreach t of local ts { ;
	generate t_`t' = `t' ;
} ;

* run through trajectory analysis with different settings ;
local n_vars : word count `dep' ;
local traj_command ;
mat result = J((`max_k' - `min_k' + 1) * (`max_d' - `min_d' + 1), 7, .) ;
local row 1 ;
local result_cols n_groups degree BIC AIC Rel_Ent Max_Post Grp_Size;

* start by looping over different polynomial order ;
forvalues d=`min_d'/`max_d' { ;
	local grps ;
	forvalues k=1/`min_k' { ;
		local grps `grps' `d' ;
	} ;
	* then loop over number of latent groups ;
	forvalues k=`min_k'/`max_k' { ;
		* then construct traj command for multivariate trajectories ;
		local traj_command multgroups(`k') ;
		forvalues i=1/`n_vars' { ;
			local var_i : word `i' of `dep';
			local min_i : word `i' of `cnorm_mins' ;
			local max_i : word `i' of `cnorm_maxs' ;
			local traj_command `traj_command' var`i'(`var_i')
								indep`i'(t_*) model`i'(cnorm)
								min`i'(`min_i')
								max`i'(`max_i')
								order`i'(`grps');
		} ;
		
		* run the trajectory analysis ;
		preserve ;
		
		traj, `traj_command' ;
		* clear out the traj_command for next round of modelling ;
		local traj_command ;
		
		* save model outputs ;
		save `output_dir'/psarc_best_poly_`d'_group_`k', replace ;
		
		* restore df for next run ;
		restore ;
		local grps `grps' `d' ;
	} ;
} ;

log close ;
