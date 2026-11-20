
#' Get the estimates of random person effects for a fitted srm or tsrm 
#'
#' @param object A fitted model object of class "tsrm"
#' @param re_type A string indicating whether Empirical Bayes Estimates ("EB") or classic ANOVA
#'                estimates ("ANOVA") should be used, Default is "EB"
#' @param ... Further arguments passed to or from other methods
#' @export

ranef <- function( object=NULL, re_type="EB" ) {

	#- collect args:
	parm 	   <- object$parm
	parm_table <- object$parm_table 
	parm_list  <- object$parm_list 
	data_list  <- object$data_list 
	names_list <- object$names_list 
	data       <- object$data 
	args_list  <- object$args_list
	model 	   <- object$model

	#- add re_type:
	args_list <- c( args_list, re_type=re_type )
	
	#- get effect estimates:
	return( get_raneffs( parm=parm, parm_table=parm_table, parm_list=parm_list, data_list=data_list, 
		model=model, args_list=args_list, names_list=names_list, data=data ) )
}
