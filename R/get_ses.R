
get_ses_information <- function( parm_list=NULL, parm_table_covs=NULL, 
	np=NULL, nd=NULL, nt=NULL, nv=NULL, 
	y=NULL, X=NULL, Zg=NULL, Zp=NULL, Zd=NULL, Zt=NULL, 
	perm_p=NULL, perm_d=NULL, perm_t=NULL,
	BETA=NULL, SIGMA_G=NULL, SIGMA_P=NULL, SIGMA_D=NULL, SIGMA_T=NULL, 
	args_list=FALSE, sigma_derivatives=NULL )
{
	#- compute V and iV:
    V <- Zp %*% SIGMA_P %*% t(Zp) + Zd %*% SIGMA_D %*% t(Zd)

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

	#- do we need the residuals?
	ey <- if ( args_list$type_vcov == "default" ) NULL else as.vector( y - X%*%BETA ) 

	#- things for cr0
	cluster <- NULL 
	if ( args_list$type_vcov %in% c("cr0","cr2") ) {

		# compute the group-specific residual:
		ey <- as.vector( y - X%*%BETA ) 

		if ( args_list$type_cluster == "group" ) {

			cluster <- list( list( idx = seq_along( ey ), sign = +1 ) )

		} else if ( args_list$type_cluster == "dyadic" ) {

			# compute mask matrices for persons and dyads (which entries in y are correlated )
			JP <- ( diag( 1, np ) %x% matrix( 1, nv*2, nv*2 ) )[perm_p, perm_p]
			JD <- ( diag( 1, nd ) %x% matrix( 1, nv*2, nv*2 ) )[perm_d, perm_d]

			# get matrix with cluster indices (these are doubled in the matrix:
			Zpers <- Zp %*% JP[,seq_len(ncol(JP)) %% 2 == 0]
			Zdyad <- Zd %*% JD[,seq_len(ncol(JD)) %% 2 == 0]

			# get row indices for person and dyad clusters; add whether it is a person
			# or dyad cluster by a "sign" in c(1,-1)
			cl_pers <- Filter( length, lapply( seq_len( ncol(Zpers) ), # list( idx=which( Zpers[,k] == 1 ), sign=1 ) ) )
				function(k) {
					idx <- which( Zpers[,k] == 1 )
					if ( !identical(idx, integer(0)) ) return( list( idx=idx, sign=1 ) ) else NULL
				} )
			)
			cl_dyad <- Filter( length, lapply( seq_len( ncol(Zdyad) ), # function(k) list( idx=which( Zdyad[,k] == 1 ), sign=-1 ) ) )
				function(k) {
					idx <- which( Zdyad[,k] == 1 )
					if ( !identical(idx, integer(0)) ) return( list( idx=idx, sign=-1 ) ) else NULL 
				} )
			)
			cluster <- c( cl_pers, cl_dyad )

		}

		# old code fopr cr0: use with full JP and JD!
		# get matrix S: 
		# S  <- Zp %*% JP %*% t( Zp ) - Zd %*% JD %*% t( Zd )
		
		# compute the meat matrix M:
		# M <- crossprod( B, ( tcrossprod( ey ) * S ) %*% B )

	}	

	#- things for Satterthwaite?
	BZmat <- NULL
	if ( args_list$type_df == "sw") {
		
		#- compute gradient components
  		NP    <- max( parm_table_covs$index)
  		NOP   <- nrow( parm_table_covs ) 
  		BZmat <- array( 0, dim = c( ncol( A ), nrow(A), NP ) )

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

		    BZmat[,,index_nn] <- BZmat[,,index_nn] + tcrossprod( pre%*%tmp, pre )
		}

	}

	#- save all relevant elements in a list and then return it:
	out <- list( V = V, B = B, A = A, X = X, ey = ey, BZmat = BZmat, cluster = cluster )
	return( out )
}

# this function compute the inverse square root of a matrix;
# taken from Imbens and Kolesar (2016) and the R package CR2
# see https://github.com/flh3/CR2/blob/master/R/S3-methods.R

mat_sqrt_inverse <- function( mat, tol=1e-10 ) 
{
	ev  <- eigen( mat, symmetric = TRUE )
    d   <- ifelse( ev$values > tol, 1 / sqrt( ev$values ), 0 )  
    return( ev$vectors %*% ( d * t( ev$vectors ) ) )
}

get_cr2_adjustment <- function( Vcc=NULL, Xc=NULL, PHI=NULL ) 
{
    Ecc <- Vcc - Xc %*% PHI %*% t(Xc)      # E[e_c e_c^T] unter dem Modell
    Dc  <- chol( Vcc )                     # t(Dc) %*% Dc = Vcc
    Cc  <- Dc %*% Ecc %*% t(Dc)
    t(Dc) %*% mat_sqrt_inverse( Cc ) %*% Dc
}

get_meat_cr <- function( cache=NULL, PHI=NULL, adjust=NULL ) 
{
    
    MEAT <- 0
	
	#- iterate across groups:
	for ( group in cache ) {

		#- iterate across clusters in a specific group
		for ( cluster in group$cluster ) {
        
        	#- get indices of clusters:
        	idx <- cluster$idx
        	
        	#- get the cluster-specific residual
        	r <- group$ey[idx]
            
            #- do we have to adjust the residual according to cr2 or cr3?
            if ( adjust == "cr2" ) {
            	Ac  <- get_cr2_adjustment( group$V[idx,idx,drop=FALSE], group$X[idx,,drop=FALSE], PHI )
		        r   <- Ac %*% r
            }

			#- compute u = B%*%r in the cr formula:
			u <- crossprod( group$B[idx,,drop=FALSE], r )
        	
        	#- add or subtract u%*%t(u) of cluster to the MEAT matrix:
			MEAT <- MEAT + cluster$sign * tcrossprod( u )
    	
    	}

    }

    return( MEAT )

}

get_degrees_of_freedom <- function( cache=NULL, vcov_covs=NULL, PHI=NULL, type=NULL )
{

	#- initialize dfs:
	p   <- dim( PHI )[1]
	dfs <- rep(0,p)

	#- some prelims:
	cmat <- diag(1,p) 

	if ( type == "sw" ) {
		
		#- sum the gradient matrices across groups:
		BZsum <- Reduce( "+", lapply( cache, '[[', "BZmat" ) )
		
	   	for (pp in seq(p) ) {
	   
	      	cvec <- cmat[,pp]
	      	#- get gradient
	      	gr <- rep( 0, dim( BZsum )[3] )
			for ( gg in seq( length( gr ) ) ) {
	      		gr[gg] <- (t(cvec)%*%(PHI%*%BZsum[,,gg]%*%PHI))%*%cvec 
	      	}
	      	#- get approximate dfs
	      	dfs[pp] <- (2*(t(cvec)%*%PHI%*%cvec)^2)/(t(gr)%*%vcov_covs%*%gr)
	   } 
	
	} else if ( type == "bm" ) {

		for (pp in seq(p) ) {
	   
	      	cvec <- cmat[,pp]

	      	d <- numeric(0); Amat <- NULL
    		for ( group in cache ) { 
    			for ( cl in group$cluster ) {
			        idx  <- cl$idx
			        Vcc  <- group$V[idx, idx, drop=FALSE]
			        Xc   <- group$X[idx, , drop=FALSE]
			        Ac   <- get_cr2_adjustment( Vcc, Xc, PHI )
			        p    <- t(Ac) %*% group$B[idx, , drop=FALSE] %*% PHI %*% cvec
			        d    <- c( d, crossprod( p, Vcc %*% p ) )
			        Amat <- cbind( Amat, crossprod( Xc, p ) )
			    }
			}
		    #- get approximate dfs
		    Omega   <- diag( d, length(d) ) - t(Amat) %*% PHI %*% Amat
		    dfs[pp] <- sum( diag( Omega ) )^2 / sum( Omega^2 )
		
		}
	}

	return( dfs )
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
	parm_table_covs$dfs <- rep( Inf, nrow( parm_table_covs ) )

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
	
	#- 1. get all the relevant information for each group
	cache <- vector( "list", ngroups )
	for ( ng in seq( ngroups ) ) {

		#- get indices:
		idx1 <- groupinfo[ng,5] - groupinfo[ng,4] + 1 
		idx2 <- groupinfo[ng,5]

		#- get group and triadic matrices:
		Zg_ng <- if (ncol(Zg) > 0) as.matrix( Zg[idx1:idx2, ] ) else matrix(0, nrow = idx2 - idx1 + 1, ncol = 0)
		Zt_ng <- if (ncol(Zt) > 0) Zt[idx1:idx2, ] else matrix(0, nrow = idx2 - idx1 + 1, ncol = 0)

		#- compute betas in groups
		cache[[ ng ]] <- get_ses_information( parm_list=parm_list,
			parm_table_covs=parm_table_covs,np=np, nd=nd, nt=nt, nv=nv,
			y=y[idx1:idx2], X=X[idx1:idx2,], Zg=Zg_ng, Zp=Zp[idx1:idx2,], Zd=Zd[idx1:idx2,], 
			Zt=Zt_ng, perm_p=perm_p, perm_d=perm_d, perm_t=perm_t,
			BETA=BETA, SIGMA_G=SIGMA_G, SIGMA_P=SIGMA_P, SIGMA_D=SIGMA_D, SIGMA_T=SIGMA_T, 
			args_list=args_list, sigma_derivatives=sigma_derivatives )
	}

	#- 2. compute the global BREAD matrix:
	BREAD <- base::solve( Reduce( "+", lapply( cache, `[[`, "A" ) ) )

	#- 3. get the covariance matrix
	vcov_beta <- switch( args_list$type_vcov,
        default = BREAD,
        cr0     = BREAD %*% get_meat_cr( cache=cache, PHI=BREAD, adjust="cr0" ) %*% BREAD,
        cr2     = BREAD %*% get_meat_cr( cache=cache, PHI=BREAD, adjust="cr2" ) %*% BREAD )

	#- 4. compute degrees of freedom:
	dfs_beta <- switch( args_list$type_df,
        z  = rep( Inf, ncol( BREAD ) ),
        sw = get_degrees_of_freedom( cache=cache, vcov_covs=vcov_covs, PHI=BREAD, type="sw" ),
        bm = get_degrees_of_freedom( cache=cache, vcov_covs=vcov_covs, PHI=BREAD, type="bm" ) )

    #- 5. compute standard errors and specific things for parm_table_beta:
    ses_beta  <- sqrt( diag( vcov_beta ) )
	
	parm_table_beta$est <- parm[idx]
	parm_table_beta$se  <- ses_beta
	parm_table_beta$z   <- with( parm_table_beta, est/se )
	parm_table_beta$dfs <- dfs_beta
	
	#- 6. combine tables and add final things:
	parm_table_covs$index <- parm_table_covs$index + max( parm_table_beta$index )
	parm_table <- rbind( parm_table_beta, parm_table_covs )

	parm_table$p   <- 2*pt(-abs( parm_table$z), df=abs(parm_table$dfs) )
	parm_table$lCI <- parm_table$est - qt(0.975,df=parm_table$dfs)*parm_table$se
	parm_table$uCI <- parm_table$est + qt(0.975,df=parm_table$dfs)*parm_table$se 
	  
	#- return parm_table
	return( parm_table )
}