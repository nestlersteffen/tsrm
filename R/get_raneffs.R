
get_raneffs_singlegroup <- function( y=NULL, X=NULL, 
	Zg=NULL, Zp=NULL, Zd=NULL, Zt=NULL, 
	BETA=NULL, SIGMA_G=NULL, SIGMA_P=NULL, SIGMA_D=NULL, SIGMA_T=NULL,
	args_list=NULL )
{
	#- compute residual:
	ey <- y - X%*%BETA
	
	#- compute random effect or pvs:
	if ( args_list$re_type == "EB") {
		
		#- compute V:
	    V <- Zp %*% SIGMA_P %*% t(Zp) +
	         Zd %*% SIGMA_D %*% t(Zd)

	    if ( ncol(Zt) > 0 ) {
	        V <- V + Zt %*% SIGMA_T %*% t(Zt)
	    }
	    if ( ncol(Zg) > 0 ) {
	        V <- V + Zg %*% SIGMA_G %*% t(Zg)
	    }
	    
	    #- inverse of V:
		iV <- base::solve( V )
		
		#- compute random effects
		bs <- (SIGMA_P%*%t(Zp))%*%( iV%*% ey )
	
	} else if ( args_list$re_type == "ANOVA") {
	
		stop("will be added at the end.")
	
	} else {
	
		stop("raneffs_type unknown.")
	
	}
	
	return( bs )
}

get_raneffs <- function( parm=NULL, parm_table=NULL, parm_list=NULL, data_list=NULL,
	model=c("srm","tsrm"), args_list=NULL, names_list=NULL, data=NULL )
{

	#- get model-specific functions
	model <- match.arg( model )
	if ( model == "srm" ) {
		include_free_parms <- srm_include_free_parameters
	} else if ( model == "tsrm" ) {
		include_free_parms <- tsrm_include_free_parameters
	} else {
		stop("False model class defined (raneffs).")
	}

	#- insert parm:
  	parm_list <- include_free_parms( parm=parm, parm_list=parm_list, 
		parm_table=parm_table )

  	#- get covariance matrices
	parm_list <- get_sigmas( parm_list=parm_list )

	#- get parm matrices:
	BETA 	<- parm_list[["BETA"]]
	SIGMA_G <- parm_list[["SIGMA_G"]]
	SIGMA_P <- parm_list[["SIGMA_P"]]
	SIGMA_D <- parm_list[["SIGMA_D"]]
	SIGMA_T <- parm_list[["SIGMA_T"]]

  	#- get matrices and groupinfo:
  	groupinfo <- data_list[["groupinfo"]]
  	y  <- data_list[["y"]]
	X  <- data_list[["X"]]
	Zg <- data_list[["Zg"]]
	Zp <- data_list[["Zp"]]
	Zd <- data_list[["Zd"]]
	np <- data_list[["np"]]
	nd <- data_list[["nd"]]

	#- get matrices and groupinfo:
	groupinfo <- data_list[["groupinfo"]]
	y  <- data_list[["y"]]
	X  <- data_list[["X"]]
	Zp <- data_list[["Zp"]]
	Zd <- data_list[["Zd"]]
	Zg <- data_list[["Zg"]] 
	Zt <- data_list[["Zt"]] 
	np <- data_list[["np"]]
	nd <- data_list[["nd"]]
	nt <- data_list[["nt"]]
	nv <- data_list[["nv"]]
	Pp <- data_list[["Pp"]]
	Pd <- data_list[["Pd"]]
	Pt <- data_list[["Pt"]]
	perm_p <- data_list[["perm_p"]]
	perm_d <- data_list[["perm_d"]]
	perm_t <- data_list[["perm_t"]]

	#- get names for matching:
	g_var  <- names_list[["g_var"]]
	p_var  <- names_list[["p_var"]]
	groups <- unique( data[,g_var] )
	
	#- make the matrices "big":
	SIGMA_P <- diag(1,np) %x% SIGMA_P
	SIGMA_P <- SIGMA_P[perm_p,perm_p] # faster than: Pp %*% ( diag(1,np) %x% SIGMA_P ) %*% t( Pp )
	SIGMA_D <- diag(1,nd) %x% SIGMA_D
	SIGMA_D <- SIGMA_D[perm_d,perm_d]
	if ( ncol(Zt) > 0 ) {
		SIGMA_T <- diag(1, nt) %x% parm_list[["SIGMA_T"]] 
		SIGMA_T <- SIGMA_T[perm_t,perm_t]
	}

	#- get no. groups:
	ngroups <- nrow( groupinfo )
	out <- vector("list", ngroups )

	#- let's go:
	for ( ng in seq( ngroups ) ) {
		
		#- get indices:
		idx1 <- groupinfo[ng,5] - groupinfo[ng,4] + 1 
		idx2 <- groupinfo[ng,5]
		
		#- fixed groups?
		BETA_ng <- BETA
		if ( args_list$fixed_group ) {
			if ( length( BETA ) > ngroups ) {
				idx <- c( ng, (ngroups+1):length(BETA) )
			} else {
				idx <- ng
			}
			BETA_ng <- as.matrix( BETA[idx,1] )
		}

		#- get group and triadic matrices:
		Zg_ng <- if (ncol(Zg) > 0) as.matrix( Zg[idx1:idx2, ] ) else matrix(0, nrow = idx2 - idx1 + 1, ncol = 0)
		Zt_ng <- if (ncol(Zt) > 0) Zt[idx1:idx2, ] else matrix(0, nrow = idx2 - idx1 + 1, ncol = 0)

		#- compute estimates of random effects 
		bs <- get_raneffs_singlegroup( y=y[idx1:idx2], X=X[idx1:idx2,,drop=FALSE], 
			Zg=Zg_ng, Zp=Zp[idx1:idx2, ], Zd=Zd[idx1:idx2, ], Zt=Zt_ng, 
			BETA=BETA_ng, SIGMA_G=SIGMA_G, SIGMA_P=SIGMA_P, SIGMA_D=SIGMA_D, SIGMA_T=SIGMA_T,
			args_list=args_list )

		#- match random effects to person ids:
		tmp_data <- data[data[,g_var] == groups[ng],]
		if ( model == "srm" ) {
			pid <- sort( unique( c(tmp_data[,p_var[1]], tmp_data[,p_var[2]] ) ) )
			#- if there are more bs than pid, the group is smaller than the rest
			if ( 2*length(pid) != nrow(bs) ) {
				bs <- bs[c(1:(2*length(pid)))]
			} 
			res <- matrix(bs, ncol=2, byrow=TRUE)
		} else {
			pid <- sort( unique( c( tmp_data[,p_var[1]], tmp_data[,p_var[2]], tmp_data[,p_var[3]] ) ) )
			if ( 3*length(pid) != length(bs) ) {
				bs <- bs[c(1:(3*length(pid)))]
			} 
			res <- matrix(bs, ncol=3, byrow=TRUE)
		}
		out[[ng]] <- cbind( groups[ng], pid, res )

	}
	
	#- final things
	out <- as.data.frame( do.call("rbind", out ) )
	colnames( out ) <- if ( model == "srm") c( g_var, "Pid", "act", "par" ) else c( g_var, "Pid", "act", "par", "judge" )
	
	#- return...
	return( out )
}