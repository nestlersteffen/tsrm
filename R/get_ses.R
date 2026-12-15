
get_cr2_meat <- function( clusters, B, X, V, ey, PHI, tol = 1e-10 ) {
    
	# arguments:
	# B = iV%*%X in a rr-group
	# X = predictor matrix in rr-group
	# V = covariance matrix of all judgments in the group
	# PHI = solve( t(X)%*%iV%*%X ) across all groups...!!!!

    #- initialize empty MEAT matrix:
    M <- matrix( 0, ncol(X), ncol(X) )
    
    #- compute the sum across person/dyad clusters:
    for ( idx in clusters ) {
        Vcc <- V[idx, idx, drop = FALSE]
        Xc  <- X[idx, , drop = FALSE]
        D   <- chol( Vcc )                          # t(D) %*% D = Vcc
        C   <- D %*% ( Vcc - Xc %*% PHI %*% t(Xc) ) %*% t(D)
        ev  <- eigen( C, symmetric = TRUE )
        d   <- ifelse( ev$values > tol, 1 / sqrt( ev$values ), 0 )   # Pseudoinverse
        Cmh <- ev$vectors %*% ( d * t( ev$vectors ) )
        A   <- t(D) %*% Cmh %*% D
        u   <- crossprod( B[idx, , drop = FALSE], A %*% ey[idx] )
        M   <- M + tcrossprod( u )
    }
    return( M )

}

get_ses_beta_singlegroup <- function( parm_list=NULL, parm_table_covs=NULL, 
	np=NULL, nd=NULL, nt=NULL, nv=NULL, 
	y=NULL, X=NULL, Zg=NULL, Zp=NULL, Zd=NULL, Zt=NULL, 
	perm_p=NULL, perm_d=NULL, perm_t=NULL,
	BETA=NULL, SIGMA_G=NULL, SIGMA_P=NULL, SIGMA_D=NULL, SIGMA_T=NULL, 
	args_list=FALSE, sigma_derivatives=NULL )
{
	#- compute V and iV:
    V <- Zp %*% SIGMA_P %*% t(Zp) +
         Zd %*% SIGMA_D %*% t(Zd)

    if ( ncol(Zt) > 0 ) {
        V <- V + Zt %*% SIGMA_T %*% t(Zt)
    }
    if ( ncol(Zg) > 0 ) {
        V <- V + Zg %*% SIGMA_G %*% t(Zg)
    }
	iV <- base::solve( V )

	#- compute A and B:
	B <- iV%*%X 
	A <- crossprod( X, B )

	#- Satterthwaite?
	if ( args_list$type_ses == "sw") {
		
		#- compute gradient components
  		NP  	 <- max( parm_table_covs$index)
  		NOP 	 <- nrow( parm_table_covs ) 
  		out      <- array( 0, dim = c( ncol( A ), nrow(A), NP + 1 ) )
  		out[,,1] <- A

  		#- we pre-compute some things:
  		if (ncol(Zg) > 0) { BZg <- crossprod(B,Zg) }
  		BZp <- crossprod(B,Zp)
  		BZd <- crossprod(B,Zd)
  		if (ncol(Zt) > 0) { BZt <- crossprod(B,Zt) }
  	
  	  	for ( nn in 1:NOP ) {
  
		  	#- get matrix type:
	    	free_nn   <- parm_table_covs[nn,]
	    	type      <- free_nn$type
	    	pos       <- c( free_nn$pos1, free_nn$pos2 )
	    	index_nn  <- free_nn$index

	    	#- get derivative:
	 		sigma_derive <- sigma_derivatives( parm_list=parm_list,
	      		type=type, pos=pos )
	  
		    #- compute derivative of V depending on matrix:
		    if ( type %in% c("SD_P","RHO_P") ) { # c("SIGMA_P")
		    	tmp <- diag(1, np ) %x% sigma_derive
		    	tmp <- tmp[perm_p, perm_p]
		    	pre <- BZp
		    } else if ( type %in% c("SD_D","RHO_D") ) { # c("SIGMA_D")
		    	tmp <- diag(1, nd ) %x% sigma_derive
		    	tmp <- tmp[perm_d, perm_d]
		    	pre <- BZd
		    } else if ( type %in% c("SD_T","RHO_T") ) {  
		    	tmp <- diag(1, nt ) %x% sigma_derive
		    	tmp <- tmp[perm_t, perm_t]
		    	pre <- BZt
		    } else if ( type %in% c("SD_G", "RHO_G") ) {
                tmp <- sigma_derive                   
                pre <- BZg
            }

		    # V_DERIVE <- Z%*%tmp%*%t(Z)
		    # out[,,nn+1] <- crossprod( B, V_DERIVE )%*%B
		    out[,,index_nn+1] <- out[,,index_nn+1] + tcrossprod( pre%*%tmp, pre )
		}

	} else if ( args_list$type_ses == "cr0" ) {

		# compute the group-specific residual:
		ey <- as.vector( y - X%*%BETA ) 

		# compute mask matrices for persons and dyads (which entries in y are correlated )
		JP <- ( diag( 1, np ) %x% matrix( 1, nv*2, nv*2 ) )[perm_p, perm_p]
		JD <- ( diag( 1, nd ) %x% matrix( 1, nv*2, nv*2 ) )[perm_d, perm_d]

		# get matrix S:
		S  <- Zp %*% JP %*% t( Zp ) - Zd %*% JD %*% t( Zd )
		
		# compute the meat matrix:
		M <- crossprod( B, ( tcrossprod( ey ) * S ) %*% B )

		# save in array:
		out <- array( 0, dim = c( ncol( A ), nrow(A), 2 ) )
		out[,,1] <- A
		out[,,2] <- M
	
	} else if ( args_list$type_ses == "default" ) { 
		
		out <- array( 0, dim = c( ncol( A ), nrow(A), 1 ) )
		out[,,1] <- A
	
	}
	
	return( out )
}

#- function to compute standard errors for the variables:

get_ses <- function( parm=NULL, parm_table=NULL, parm_list=NULL, data_list=NULL, 
	args_list=NULL, model=c("srm","tsrm","htsrm") )  
{

	#- get model-specific functions.
	model <- match.arg( model )
	if ( model == "srm" ) {
		include_free_parms <- srm_include_free_parameters
        sigma_derivatives  <- srm_sigma_derivatives
	} else if ( model == "tsrm" ) {
		include_free_parms <- tsrm_include_free_parameters
		sigma_derivatives  <- tsrm_sigma_derivatives
	} else if ( model == "htsrm" ) {
		include_free_parms <- htsrm_include_free_parameters
		sigma_derivatives  <- htsrm_sigma_derivatives
	} else {
		stop("False model class defined (get_ses).")
	}

	#- insert parm
	parm_list <- include_free_parms( parm=parm, parm_list=parm_list, 
		parm_table=parm_table )

	#- divide parm_table and parm:
	idx <- which( parm_table$type == "BETA")
	parm_table_beta <- parm_table[idx,]
	parm_table_covs <- parm_table[-idx,]
	parm_table_covs$index <- parm_table_covs$index - max( parm_table_beta$index )

	#- compute standard errors for variance and covariance parms:
	hessian_full <- numDeriv::jacobian( x=parm, func=compute_gradfct, 
	    parm_list=parm_list, parm_table=parm_table, data_list=data_list, 
		args_list=args_list, model=model, both=FALSE, method = "Richardson" )
	vcov_full <- base::solve( hessian_full )
	vcov_covs <- vcov_full[-idx, -idx, drop=FALSE]

	ses_covs  <- suppressWarnings( sqrt( diag( vcov_covs ) ) )
	parm_table_covs$est <- parm[-idx]
	parm_table_covs$se  <- ses_covs
	parm_table_covs$z   <- with( parm_table_covs, est/se )   
	parm_table_covs$p   <- 2 * pnorm( -abs( parm_table_covs$z ) )
	parm_table_covs$lCI <- parm_table_covs$est - 1.96*parm_table_covs$se
	parm_table_covs$uCI <- parm_table_covs$est + 1.96*parm_table_covs$se 

	#- now we compute the standard errors for the fixed effects:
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
	perm_p <- data_list[["perm_p"]]
	perm_d <- data_list[["perm_d"]]
	perm_t <- data_list[["perm_t"]]
	
	#- compute covariance matrices:
	parm_list <- get_sigmas( parm_list=parm_list )

	#- get entries in parm_table:
	BETA 	<- parm_list[["BETA"]]
	SIGMA_G <- parm_list[["SIGMA_G"]]
	SIGMA_P <- parm_list[["SIGMA_P"]]
	SIGMA_D <- parm_list[["SIGMA_D"]]
	SIGMA_T <- parm_list[["SIGMA_T"]]

 	#- make them big matrices:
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
	result  <- vector( "list", ngroups )

	#- compute group-specific components:
	for ( ng in seq( ngroups ) ) {

		#- get indices:
		idx1 <- groupinfo[ng,5] - groupinfo[ng,4] + 1 
		idx2 <- groupinfo[ng,5]

		#- get group and triadic matrices:
		Zg_ng <- if (ncol(Zg) > 0) as.matrix( Zg[idx1:idx2, ] ) else matrix(0, nrow = idx2 - idx1 + 1, ncol = 0)
		Zt_ng <- if (ncol(Zt) > 0) Zt[idx1:idx2, ] else matrix(0, nrow = idx2 - idx1 + 1, ncol = 0)

		#- compute betas in groups
		result[[ ng ]] <- get_ses_beta_singlegroup( parm_list=parm_list,
			parm_table_covs=parm_table_covs,np=np, nd=nd, nt=nt, nv=nv,
			y=y[idx1:idx2], X=X[idx1:idx2,], Zg=Zg_ng, Zp=Zp[idx1:idx2,], Zd=Zd[idx1:idx2,], 
			Zt=Zt_ng, perm_p=perm_p, perm_d=perm_d, perm_t=perm_t,
			BETA=BETA, SIGMA_G=SIGMA_G, SIGMA_P=SIGMA_P, SIGMA_D=SIGMA_D, SIGMA_T=SIGMA_T, 
			args_list=args_list, sigma_derivatives=sigma_derivatives )
	}

	#- compute sum of matrices:
	result <- Reduce( "+", lapply( result, function( x ) x ) )
	
	#- compute standard errors:
	BREAD <- base::solve( result[,,1] )
	vcov_beta <- if ( args_list$type_ses == "default" ) BREAD else BREAD %*% result[,,2] %*% BREAD
	ses_beta  <- sqrt( diag( vcov_beta ) )
	parm_table_beta$est <- parm[idx]
	parm_table_beta$se  <- ses_beta
	parm_table_beta$z   <- with( parm_table_beta, est/se )
	
	#- for the p-value we use the standard test or the Sattertwhaite approximation
	if ( args_list$type_ses == "sw" ) {
		
		p    <- ncol(X)
		cmat <- diag(1,p) 
	   	dfs  <- rep(0,p)
	   	for (pp in seq(p) ) {
	      	cvec <- cmat[,pp]
	      	#- get gradient
	      	gr <- rep( 0, dim( result )[3] - 1 )
			for ( gg in seq( length( gr ) ) ) {
	      		gr[gg] <- (t(cvec)%*%(vcov_beta%*%result[,,gg+1]%*%vcov_beta))%*%cvec 
	      	}
	      	#- get approximate dfs
	      	dfs[pp] <- (2*(t(cvec)%*%vcov_beta%*%cvec)^2)/(t(gr)%*%vcov_covs%*%gr)
	   } 
	   parm_table_beta$dfs <- dfs
	   parm_table_covs$dfs <- rep( 1, nrow( parm_table_covs) )
	   parm_table_beta$p   <- 2*pt(-abs( parm_table_beta$z), df=abs(dfs) )
	   parm_table_beta$lCI <- parm_table_beta$est - qt(0.975,df=parm_table_beta$dfs)*parm_table_beta$se
	   parm_table_beta$uCI <- parm_table_beta$est + qt(0.975,df=parm_table_beta$dfs)*parm_table_beta$se 
	   
	} else { 
	
		parm_table_beta$p   <- 2 * pnorm( -abs( parm_table_beta$z ) )  
		parm_table_beta$lCI <- parm_table_beta$est - qnorm(0.975)*parm_table_beta$se
		parm_table_beta$uCI <- parm_table_beta$est + qnorm(0.975)*parm_table_beta$se 
	
	} 

	#- combine tables and add final information:
	parm_table_covs$index <- parm_table_covs$index + max( parm_table_beta$index )
	parm_table <- rbind( parm_table_beta, parm_table_covs )
	
	#- return parm_table
	return( parm_table )
}