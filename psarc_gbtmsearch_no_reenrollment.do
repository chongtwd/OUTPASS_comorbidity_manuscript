/* 

Script to perform trajectory analysis with traj including quality control
and other metrics. Specify degree range and number of groups to search over.
Requires the traj package to be installed.



inputs
1. df - dta file containing dataset of interest
2. ts - time intervals in integers e.g days, months etc
3. min_k - integer specifying minimum number of groups to fit
4. max_k - integer specifying maximum number of groups to fit
5. min_d - integer specifying lowest degree polynomial to fit
6. max_d - integer specifying highest degree polynomial to fit
7. dep - list of dependent variables to model
8. cnorm_mins - min values for the cnorm models
9. cnorm_maxs - max values for the cnorm models
10. output_dir - output directory

*/

#delimit ;
clear all ;

* specify input variables ;
local df Z:/OUTPASS/Projects/David_Chong/data_clean/OUTPASS_baseline_comorb_treat_response_cleaned_no_reenrollment.dta ;
local ts 0 3 6 12 ;
local min_k 1 ;
local max_k 10 ;
local min_d 1 ;
local max_d 3 ;
local dep psarc_swol* psarc_tend* psarc_phys_global* psarc_pat_global*;
local cnorm_mins 0 0 0 0;
local cnorm_maxs 70 70 10 10;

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
		
		* Save the results of the analysis ;
		matrix result[`row', 1] = `k' ;
		matrix result[`row', 2] = `d' ;
		matrix result[`row', 3] = e(BIC_n_subjects) ;
		matrix result[`row', 4] = e(AIC) ;
		
		* save grouping ;
		save `output_dir'/psarc_k`k'_d`d'_grps_no_reenrollment, replace ;
		
		* construct coefficient matrix ;
		local coef_nrows `n_vars' * `k' ;
		mat model_coefs = J(`coef_nrows', `d' + 2, .) ;
		local mc_colnames ;
		forvalues dcn=0/`d' { ;
		    local mc_colnames `mc_colnames' x`dcn' ;
		} ;
		local mc_colnames `mc_colnames' group ;
		matrix colnames model_coefs = `mc_colnames' ;
		
		* save coefficients from models ;
		matrix coefs_temp = e(b) ;
		local row_counter 1 ;
		local coef_cursor 1 ;
		local mc_rownames ;
		forvalues varcomp=1/`n_vars' { ;
		    local cur_var : word `varcomp' of `dep' ;
		    forvalues grpn=1/`k' { ;
			    forvalues ordn=0/`d' { ;
				    matrix model_coefs[`row_counter', `ordn' + 1] = coefs_temp[1, `coef_cursor'] ;
					local ++coef_cursor ;
				} ;
				matrix model_coefs[`row_counter', `d' + 2] = `grpn' ;
				local mc_rownames `mc_rownames' `cur_var' ;
			    local ++row_counter ;
			} ;
			local ++coef_cursor ;
		} ;
		matrix rownames model_coefs = `mc_rownames' ;
		
		* calculate entropy ;
		forvalues i=1/`k' { ;
		    if `i' == 1 { ;
				generate _traj_ent = log(_traj_ProbG`i') * _traj_ProbG`i' ;
			} ;
			else { ;
				replace _traj_ent = _traj_ent + log(_traj_ProbG`i') * _traj_ProbG`i' ;
			} ;
		} ;
		replace _traj_ent = 0 if missing(_traj_ent) ;
		count ;
		local n `r(N)' ;
		quietly sum(_traj_ent) ;
		local total_entropy 1 + (`r(sum)') / (`n' + log(`k')) ;
		display `total_entropy' ;
		
		* calculate max posterior probability ;
		egen _max_post = rowmax(_traj_ProbG*) ;
		quietly sum(_max_post) ;
		local max_post `r(mean)' ;
		
		* calculate group proportions ;
		quietly tabulate _traj_Group, matcell(temp) ;
		matrix temp = temp / r(N) ;
		local grp_size = 0 ;
		forvalues r=1/`k' { ;
			if temp[`r', 1] < 0.05 { ;
				local grp_size 1 ;
				break ;
			} ;
		} ;		
		
		* update result matrix ;
		matrix result[`row', 5] = `total_entropy' ;
		matrix result[`row', 6] = `max_post' ;
		matrix result[`row', 7] = `grp_size' ;
		
		* save coefficient matrix ;
		clear ;
		svmat model_coefs, names(col) ;
		gen var = "" ;
		local rn_count : word count `mc_rownames' ; 
        forvalues i = 1/`rn_count' { ;
            replace var = "`:word `i' of `mc_rownames''" in `i' ;
        } ;
		save `output_dir'/psarc_k`k'_d`d'_model_coefs_no_reenrollment, replace ;
		
		* restore original dataframe for next run ;
		restore ;
		
		* expand number of groups and next row;
		local grps `grps' `d' ;
		local ++row ;
	} ;
} ;

display "`result_cols'" ;
matrix colnames result = `result_cols' ;
clear ;
svmat double result, names(col) ;
save `output_dir'/psarc_gbtmsearch_no_reenrollment, replace;

log close ;
