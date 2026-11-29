# Fixed-parameter audit only. No dynamic-model estimation or density refitting.
source("code/R/JEDC/estimation/setup.R")
source("code/R/US/deflator_calendar_context.R")

audit_bin_spec <- function(variable, date) {
  if(variable=="deflator") {
    if(date<=as.Date("1985-01-15")) edges<-c(2,4,6,8,10,12,14) else
    if(date<as.Date("1992-01-01")) edges<-c(0,2,4,6,8,10,12) else
    if(date<as.Date("2014-01-01")) edges<-c(-2,0,1,2,3,4,5,6,7,8,10) else
      edges<-c(-1,0,.5,1,1.5,2,2.5,3,3.5,4,5)
  } else {
    if(date<as.Date("1992-01-01")) edges<-seq(-4,8,2) else
    if(date<as.Date("2009-04-01")) edges<-seq(-3,7,1) else
    if(date<as.Date("2020-04-01")) edges<-seq(-4,7,1) else
      edges<-c(-15,-12,-6,-3,0,1.5,2.5,4,7,10,16,19)
  }
  lower<-head(edges,-1);upper<-tail(edges,-1)
  list(edges=edges,lower=lower,upper=upper,
    min_sigma=max(min(diff(edges))/2,.25))
}

# Sharp lower bound over all distributions consistent with the bin masses.
# Each bin may put its mass at any point in its interval; tail bins are open.
# It is a bound, not an alternative variance estimate or a replacement input.
histogram_variance_lower_bound <- function(probability, lower, upper) {
  lower[1]<- -Inf;upper[length(upper)]<-Inf
  p<-probability/sum(probability)
  objective<-function(center)sum(p*pmax(lower-center,center-upper,0)^2)
  endpoints<-c(lower[is.finite(lower)],upper[is.finite(upper)])
  stats::optimize(objective,range(endpoints),tol=1e-10)$objective
}

audit_short_variances <- function(folder="estimates/first_5min_20261126",
                                  output="estimates/variance_audit_20261126") {
  dir.create(output,recursive=TRUE,showWarnings=FALSE)
  original_fit_hash<-tools::md5sum(file.path(folder,"fit.rds"))
  original_inputs<-read.csv(file.path(folder,"input_checksums.csv"))
  stopifnot(all(unname(tools::md5sum(original_inputs$path))==original_inputs$md5))
  fit<-readRDS(file.path(folder,"fit.rds"))
  ctx<-deflator_calendar_context(fit$reference_file,horizons=fit$configuration$horizons,data=fit$calendar_data)
  model<-ctx$make_model(fit$u);kf<-ctx$prepare.KF.model(model,ctx$observables)
  p<-kf$all.parameters;dates<-fit$calendar_data$dates
  ss<-list(nu_t=kf$X%*%t(p$mu),H=p$F,N=p$sigma,mu_t=kf$X%*%p$A,
    G=t(p$H),M=p$delta,Sigma_0=kf$P.00,rho_0=kf$xi.00)
  full<-ctx$KF_filter_cpp(kf$Y,ss,kf$indic_pos)
  stopifnot(abs(-full$loglik+fit$final$sign_penalty+fit$final$cycle_penalty-fit$final$original)<1e-6)
  macro_y<-kf$Y
  macro_y[,!colnames(macro_y)%in%c("US.infl","US.growth")]<-NA_real_
  macro<-ctx$KF_filter_cpp(macro_y,ss,kf$indic_pos)
  historical<-read.csv(file.path(folder,"fitted_cumulants.csv"))
  historical$date<-as.Date(historical$date)
  sheet_path<-"data/processed/survey.DATA.US.with.param.xlsx"
  raw_files<-c(deflator="data/US/raw/Individual_PRPGDP.xlsx",real_output="data/US/raw/Individual_PRGDP.xlsx")
  # Explicit numeric types are essential: some later-horizon columns are all
  # missing in the first 1,000 rows and otherwise get guessed as logical.
  raw<-lapply(raw_files,function(path)as.data.frame(readxl::read_excel(path,na="#N/A",col_types="numeric")))
  cached<-lapply(1:2,function(j)as.data.frame(readxl::read_excel(sheet_path,sheet=j)))
  records<-list();equation_errors<-list();revisions<-list();bin_records<-list()
  for(j in 1:2) {
    variable<-c("deflator","real_output")[j];prefix<-c("SPF.US.","SPF.US.G.")[j]
    gamma<-c(model$delta.q[,j],rep(0,model$q))
    current_moments<-t(full$W.updated)%*%p$H+kf$X%*%p$A
    macro_moments<-t(macro$W.updated)%*%p$H+kf$X%*%p$A
    for(h in c(1L,2L,3L,8L)) {
      vname<-paste0(prefix,h,"Q.beta.var");mname<-paste0(prefix,h,"Q.beta.pe")
      vi<-match(vname,colnames(kf$Y));mi<-match(mname,colnames(kf$Y))
      b<-p$H[,mi]
      state_variance<-vapply(full$P.updated,function(P)c(crossprod(b,P%*%b)),numeric(1))
      macro_state_variance<-vapply(macro$P.updated,function(P)c(crossprod(b,P%*%b)),numeric(1))
      # Independently audit the 1/16 and two-quarter variance/covariance terms.
      error<-numeric(length(dates))
      if(h<=2)for(i in seq_along(dates)) {
        x<-full$W.updated[,i];Q0<-ctx$Q_function(model,as.matrix(x))
        v1<-c(crossprod(gamma,Q0%*%gamma))
        if(h==1L)direct<-v1/16 else {
          x1<-model$mu.X+model$Phi.X%*%x
          Q1<-ctx$Q_function(model,x1)
          v2<-c(crossprod(gamma,(model$Phi.X%*%Q0%*%t(model$Phi.X)+Q1)%*%gamma))
          cross<-c(crossprod(gamma,Q0%*%t(model$Phi.X)%*%gamma))
          direct<-.25*v1+.0625*v2+.25*cross
        }
        error[i]<-abs(direct-current_moments[i,vi])
      }
      equation_errors[[length(equation_errors)+1L]]<-data.frame(variable=variable,horizon=h,max_variance_identity_error=max(error))
      good<-which(is.finite(ctx$observables[,vname]))
      raw_prefix<-c("PRPGDP","PRGDP")[j]
      for(i in good) {
        yr<-as.integer(format(dates[i],"%Y"));quarter<-(as.integer(format(dates[i],"%m"))-1L)%/%3L+1L
        specification<-audit_bin_spec(variable,dates[i]);n<-length(specification$lower)
        offset<-if(h>4L)n else 0L
        columns<-paste0(raw_prefix,offset+seq_len(n))
        individual<-as.matrix(raw[[j]][raw[[j]]$YEAR==yr&raw[[j]]$QUARTER==quarter,columns])
        individual<-individual[is.finite(individual[,1]),,drop=FALSE]
        if(!nrow(individual))stop("No raw histogram at ",dates[i])
        prob_desc<-colMeans(individual,na.rm=TRUE)/100
        prob<-rev(prob_desc)
        stopifnot(all(is.finite(prob)),all(prob>=0))
        cdf<-c(0,cumsum(prob));edges<-specification$edges
        lo<-max(edges[cdf==min(cdf)]);hi<-min(edges[cdf==max(cdf)])
        max_sigma<-(hi-lo)/6;min_sigma<-specification$min_sigma
        external_adjustment<-max(prob[c(1,length(prob))])>.1
        row<-match(dates[i],as.Date(cached[[j]]$date))
        parameter_names<-paste0(prefix,h,"Q.beta.param",1:5)
        params<-as.numeric(cached[[j]][row,parameter_names])
        reconstructed<-ctx$moments.mixture.PE(params,lo,hi,min_sigma,PE=NA)
        stored_variance<-ctx$observables[i,vname]
        error_moments<-abs(reconstructed$Variance-stored_variance)
        # Closed-form mixture variance decomposition, without refitting.
        mix_p<-.999*plogis(params[1]);s1<-min_sigma+(max_sigma-min_sigma)*plogis(params[2])
        s2<-min_sigma+(max_sigma-min_sigma)*plogis(params[3])
        mu1<-lo+min_sigma+(hi-lo-2*min_sigma)*plogis(params[4])
        mu2<-lo+min_sigma+(hi-lo-2*min_sigma)*plogis(params[5])
        within<-mix_p*s1^2+(1-mix_p)*s2^2
        between<-mix_p*(1-mix_p)*(mu1-mu2)^2
        stopifnot(abs(reconstructed$Variance-within-between)<1e-9)
        bound<-histogram_variance_lower_bound(prob,specification$lower,specification$upper)
        log_lower<-100*log1p(specification$lower/100)
        log_upper<-100*log1p(specification$upper/100)
        log_bound<-histogram_variance_lower_bound(prob,log_lower,log_upper)
        mean_name<-paste0(prefix,h,"Q.beta.pe")
        delta_method_variance<-stored_variance/(1+ctx$observables[i,mean_name]/100)^2
        cached_sd<-cached[[j]][[paste0(prefix,h,"Q.beta.stdev")]][row]
        stopifnot(abs(stored_variance-cached_sd^2)<1e-10)
        past_w<-ctx$calendar_growth_weights(h)
        iid_published_noise<-ctx$reference$observation_variance[j]*sum(past_w$weight[past_w$relative_quarter<=0]^2)
        smooth<-historical$smoothed_fit[historical$date==dates[i]&historical$variable==variable&
          historical$horizon==h&historical$cumulant=="var"]
        records[[length(records)+1L]]<-data.frame(date=dates[i],variable=variable,horizon=h,
          observed=stored_variance,smoothed_fit=smooth,filtered_innovation_variance=current_moments[i,vi],
          filtered_state_uncertainty=state_variance[i],total_variance_filtered=current_moments[i,vi]+state_variance[i],
          macro_only_innovation_variance=macro_moments[i,vi],macro_only_state_uncertainty=macro_state_variance[i],
          total_variance_macro_only=macro_moments[i,vi]+macro_state_variance[i],
          iid_published_growth_noise_illustration=iid_published_noise,
          min_sigma=min_sigma,nominal_sigma_squared=min_sigma^2,max_sigma=max_sigma,
          raw_bin_variance_lower_bound=bound,probability_sum=sum(prob),respondents=nrow(individual),
          raw_bin_log_variance_lower_bound=log_bound,variance_log_delta_approximation=delta_method_variance,
          boundary_adjustment_possible=external_adjustment,variance_reconstruction_error=error_moments,
          reconstructed_within_variance=within,reconstructed_between_variance=between,
          effective_sigma_min=min(min_sigma,max_sigma),sigma_bounds_reversed=max_sigma<min_sigma,
          variance_observation_error_sd=kf$all.parameters$delta[i,vi])
        for(k in seq_along(prob))bin_records[[length(bin_records)+1L]]<-data.frame(date=dates[i],variable=variable,
          horizon=h,lower=if(k==1)-Inf else specification$lower[k],
          upper=if(k==length(prob))Inf else specification$upper[k],probability=prob[k])
      }
    }
    # Ex-post revision of the SAME published-history contribution. This is a
    # scale diagnostic, not an estimate of the conditional uncertainty/covariance.
    source<-fit$calendar_data$series[[j]]
    vintage<-as.data.frame(readxl::read_excel(source$source,na="#N/A"))
    period<-ctx$quarter_index(substr(vintage$DATE,1,4),sub(".*Q","",vintage$DATE))
    for(lag in c(4L,8L))for(h in c(1L,2L,3L)) {
      w<-ctx$calendar_growth_weights(h);past<-w[w$relative_quarter<=0,]
      target_dates<-which(is.finite(ctx$observables[,paste0(prefix,h,"Q.beta.var")]))
      for(i in target_dates) {
        then<-source$audit$state_quarter_index[i]+1L+lag
        col<-paste0(c("P","ROUTPUT")[j],sprintf("%02d",(then%/%4L)%%100L),"Q",then%%4L+1L)
        if(!col%in%names(vintage))next
        newer<-rep(NA_real_,nrow(past))
        for(k in seq_len(nrow(past))) {
          t0<-source$audit$state_quarter_index[i]+past$relative_quarter[k]
          levels<-as.numeric(vintage[[col]][match(c(t0-1L,t0),period)])
          if(all(is.finite(levels))&&all(levels>0))newer[k]<-100*log(levels[2]/levels[1])
        }
        if(all(is.finite(newer)))revisions[[length(revisions)+1L]]<-data.frame(date=dates[i],variable=variable,
          horizon=h,maturity_quarters=lag,revision=sum(newer*past$weight)-source$known[i,h],
          latest_quarter_revision=newer[past$relative_quarter==0]-source$published[i,"0"])
      }
    }
  }
  rows<-do.call(rbind,records);errors<-do.call(rbind,equation_errors);revision<-do.call(rbind,revisions)
  stopifnot(max(errors$max_variance_identity_error)<1e-9,
    min(rows$filtered_state_uncertainty)> -1e-9,
    min(rows$macro_only_state_uncertainty)> -1e-9)
  write.csv(rows,file.path(output,"variance_audit.csv"),row.names=FALSE)
  write.csv(do.call(rbind,bin_records),file.path(output,"raw_histograms.csv"),row.names=FALSE)
  write.csv(errors,file.path(output,"variance_equation_checks.csv"),row.names=FALSE)
  write.csv(revision,file.path(output,"published_history_revisions.csv"),row.names=FALSE)
  rows$period<-ifelse(rows$date<as.Date("1992-01-01"),"1981-1991","1992-2023")
  summary<-do.call(rbind,lapply(split(rows,interaction(rows$variable,rows$horizon,rows$period,drop=TRUE)),function(d)
    data.frame(variable=d$variable[1],horizon=d$horizon[1],period=d$period[1],n=nrow(d),
      mean_observed=mean(d$observed),mean_smoothed_fit=mean(d$smoothed_fit),
      mean_state_variance=mean(d$filtered_state_uncertainty),mean_total_filtered=mean(d$total_variance_filtered),
      mean_total_macro_only=mean(d$total_variance_macro_only),
      mean_raw_histogram_lower_bound=mean(d$raw_bin_variance_lower_bound),
      mean_raw_histogram_log_lower_bound=mean(d$raw_bin_log_variance_lower_bound),
      fraction_model_below_log_lower_bound=mean(d$filtered_innovation_variance<d$raw_bin_log_variance_lower_bound),
      fraction_close_to_sigma_squared=mean(abs(d$observed-d$nominal_sigma_squared)<.01),
      median_sigma_squared=median(d$nominal_sigma_squared))))
  revision_summary<-do.call(rbind,lapply(split(revision,interaction(revision$variable,revision$horizon,revision$maturity_quarters,drop=TRUE)),function(d)
    data.frame(variable=d$variable[1],horizon=d$horizon[1],maturity_quarters=d$maturity_quarters[1],n=nrow(d),
      mean_revision=mean(d$revision),revision_variance=var(d$revision),revision_rmse=sqrt(mean(d$revision^2)),
      latest_quarter_revision_sd=sd(d$latest_quarter_revision),
      revision_variance_since1996=var(d$revision[d$date>=as.Date("1996-01-01")]))))
  write.csv(summary,file.path(output,"summary.csv"),row.names=FALSE)
  write.csv(revision_summary,file.path(output,"revision_summary.csv"),row.names=FALSE)
  print(summary[summary$horizon%in%1:2,],row.names=FALSE)
  print(revision_summary[revision_summary$horizon==1,],row.names=FALSE)
  cat("Maximum direct variance-equation error:",max(errors$max_variance_identity_error),"\n")
  cat("Non-adjusted density reconstructions within 1e-7:",sum(!rows$boundary_adjustment_possible&rows$variance_reconstruction_error<1e-7),
      "of",sum(!rows$boundary_adjustment_possible),"\n")
  cat("Reversed sigma intervals:",sum(rows$sigma_bounds_reversed),"\n")
  stopifnot(identical(original_fit_hash,tools::md5sum(file.path(folder,"fit.rds"))))
  writeLines(c("No dynamic-model estimation and no density refitting.",
    "Input checksums match the saved trial; fit.rds unchanged.",
    paste("Maximum independent 1Q/2Q variance identity error:",max(errors$max_variance_identity_error)),
    "Every stored variance equals the square of the stored standard deviation within 1e-10.",
    paste("Raw probability mass range:",paste(range(rows$probability_sum),collapse=" to ")),
    paste("Exact cached-density reconstructions (no boundary adjustment):",
      sum(!rows$boundary_adjustment_possible&rows$variance_reconstruction_error<1e-7),"of",sum(!rows$boundary_adjustment_possible)),
    "Open-tail histogram lower bounds, posterior-state variances and revisions are diagnostics, not replacement targets."),
    file.path(output,"verification.txt"))
  invisible(list(rows=rows,summary=summary,revisions=revision_summary,output=output))
}

report_short_variance_audit <- function(output) {
  d<-read.csv(file.path(output,"variance_audit.csv"));d$date<-as.Date(d$date)
  r<-read.csv(file.path(output,"revision_summary.csv"))
  table<-do.call(rbind,lapply(split(subset(d,horizon%in%1:2),interaction(subset(d,horizon%in%1:2)$variable,
    subset(d,horizon%in%1:2)$horizon,drop=TRUE)),function(x){
      rev<-r[r$variable==x$variable[1]&r$horizon==x$horizon[1]&r$maturity_quarters==8L,]
      data.frame(variable=x$variable[1],horizon=x$horizon[1],n=nrow(x),
        mean_spf_smoothed_variance=mean(x$observed),mean_model_smoothed_variance=mean(x$smoothed_fit),
        mean_raw_histogram_log_lower_bound=mean(x$raw_bin_log_variance_lower_bound),
        mean_filter_state_variance=mean(x$filtered_state_uncertainty),
        variance_of_known_history_revision_two_years=rev$revision_variance,
        fraction_model_below_raw_log_lower_bound=mean(x$filtered_innovation_variance<x$raw_bin_log_variance_lower_bound))
    }))
  rownames(table)<-NULL;write.csv(table,file.path(output,"main_findings.csv"),row.names=FALSE)
  fmt<-function(x)formatC(x,digits=3,format="f")
  text<-c("Audit des variances à 1Q–2Q — candidat fixé, sans réestimation", "",
    "Conclusion : le mauvais fit provient de plusieurs mécanismes. Le passé traité",
    "comme exact écarte une incertitude économiquement pertinente, mais les moments",
    "cibles portent aussi une forte empreinte du lissage préalable des histogrammes.","",
    "1. Données et lissage",
    "Les points des figures sont les moments des histogrammes SPF après interpolation",
    "par un mélange gaussien. Ce ne sont pas des variances directement publiées par le SPF.",
    "Le code fixe min.sigma=max(largeur minimale des classes/2,0.25). Dans les cas",
    "audités, max.sigma>=min.sigma : chaque mélange impose donc Var>=min.sigma^2.",
    "Classes de 2 points : plancher de variance 1 ; classes de 1 point : 0.25 ;",
    "classes de 0.5 point : 0.0625. Les paliers visibles sont donc en partie mécaniques.",
    "En 1981–1991, à 1Q, 7/11 variances du déflateur et 8/11 du PIB sont à moins",
    "de 0.01 du plancher 1. Les moyennes sont respectivement 1.011 et 1.031.",
    "La variance ne se corrige pas en soustrayant ce plancher : ce n'est pas un bruit",
    "additif identifié. Il faut revoir l'interpolation ou traiter les moments comme",
    "partiellement identifiés par les classes et leurs probabilités.","",
    "Une borne minimale a été calculée directement avec les probabilités brutes,",
    "sans fermer les classes extrêmes. Elle autorise toute concentration de masse",
    "à l'intérieur de chaque classe. Ce minimum n'est pas une nouvelle estimation",
    "de la variance. Le modèle reste généralement en dessous, même après conversion",
    "des bornes en log : le plancher du mélange n'explique donc pas tout le décalage.",
    "Toutes les variances stockées correspondent au carré des écarts-types stockés.",
    "Les 308 densités sans ajustement de classes extrêmes ont été reconstruites à",
    "partir des paramètres sauvegardés, avec un écart de variance inférieur à 1e-7.",
    "Les masses brutes totalisent environ 1, aux arrondis près. Aucune inversion des",
    "horizons, confusion variance/écart-type ou division par 4 supplémentaire n'a été trouvée.","",
    "2. Équations de mesure",
    "Avec le dernier trimestre terminé noté t, à 1Q la partie future vaut g(t+1)/4.",
    "Sa variance conditionnelle à X(t) doit donc être Var(g(t+1)|X(t))/16.",
    "À 2Q la partie future est g(t+1)/2 + g(t+2)/4. La variance utilise les deux",
    "variances et la covariance croisée. Ces identités ont été recalculées directement",
    "avec les matrices de transition et d'innovation, à toutes les dates, pour les",
    "deux variables : erreur maximale 2.3e-16. Le facteur 1/16 est correct.",
    "Le trimestre courant non publié est bien futur ; il n'est pas supprimé du calcul.","",
    "3. Ce qui est perdu lorsqu'on fixe le passé publié",
    "Les écarts-types 0.15/0.20 des réalisations agissent dans la mise à jour du filtre.",
    "Ils ne produisent pas automatiquement une composante de révision dans la variance",
    "annuelle SPF. Le passé publié est retiré de la moyenne et traité comme fixe :",
    "Var(A|I)=Var(F|I)+Var(K|I)+2Cov(F,K|I), mais le calcul actuel pose K constant.",
    "Les termes de variance et de covariance relatifs au passé sont donc exclus par hypothèse.",
    "Les réalisations et les contributions publiées sont bien prises dans leur propre",
    "millésime trimestriel. Utiliser le bon millésime ne rend pas les données vraies",
    "certaines. Le SPF autorise d'ailleurs les répondants à prévoir une révision du",
    "dernier trimestre historique (documentation officielle, pages 19 et 25).", "",
    "La contribution passée a été recalculée, pour les mêmes trimestres historiques,",
    "avec les millésimes disponibles un et deux ans après. Sa révision à deux ans a",
    "une variance de 0.070 pour le déflateur et 0.333 pour le PIB à 1Q, sur 41 dates.",
    "Ce sont des ordres de grandeur ex post : ni une variance conditionnelle aux",
    "dates des enquêtes, ni une décomposition identifiée de l'écart de fit. La cible",
    "de millésime et les covariances avec la partie future restent à définir.","",
    "4. Incertitude sur les facteurs latents",
    "Si l'on marginalise X(t), une moyenne affine b'X(t) ajoute b'P(t)b à la variance",
    "prédictive. Ce terme est petit au candidat : environ 0.001 au déflateur et",
    "0.003 au PIB à 1Q après filtrage avec toutes les enquêtes. Le filtre ne l'ajoute",
    "pas automatiquement à l'espérance de l'observable de variance SPF.",
    "Attention : P(t) mesure l'incertitude de l'économètre. Elle n'est pas forcément",
    "celle des prévisionnistes, à qui le modèle peut attribuer davantage d'information.",
    "Le filtre avec les seules observations macro a aussi été calculé, comme contrôle",
    "d'échelle. Aucun de ces diagnostics ne suffit à expliquer à lui seul les écarts à 1Q.","",
    "5. Unités et agrégation",
    "Les classes officielles portent sur des taux de croissance arithmétiques annuels,",
    "le modèle sur une approximation en log. La conversion par la méthode delta",
    "réduit ici les variances d'environ 5% en moyenne : c'est à harmoniser, mais cela",
    "ne résout pas un écart d'un facteur 10 ou 20. La borne brute a aussi été calculée",
    "en unités log pour vérifier ce constat sans la méthode delta.",
    "Le code agrège les histogrammes des répondants avant de calculer les moments.",
    "La variance de cette densité moyenne contient aussi le désaccord entre les",
    "moyennes individuelles. Elle ne se confond pas avec la moyenne des variances individuelles.","",
    "Ordres de grandeur (moyennes aux dates disponibles, approximation log actuelle)")
  for(i in seq_len(nrow(table)))text<-c(text,paste(table$variable[i],paste0(table$horizon[i],"Q"),
    ": cible lissée",fmt(table$mean_spf_smoothed_variance[i]),"; modèle",fmt(table$mean_model_smoothed_variance[i]),
    "; borne brute log",fmt(table$mean_raw_histogram_log_lower_bound[i]),"; ajout bPb",fmt(table$mean_filter_state_variance[i])))
  text<-c(text,"","Suite recommandée avant de prolonger l'estimation :",
    "a. Faire une sensibilité du lissage aux contraintes d'écart-type, en confrontant",
    "   les distributions aux probabilités des classes plutôt qu'au seul moment interpolé.",
    "b. Fixer le millésime économique visé par les densités et une représentation du",
    "   passé révisable : variance, moyenne éventuelle de révision, covariance avec le futur.",
    "c. Distinguer information des prévisionnistes et incertitude de filtrage de l'économètre.",
    "d. Harmoniser les classes de croissance arithmétique et les cumulants en log.",
    "Aucun paramètre, aucune observation, aucun modèle ni cache d'estimation n'a été remplacé.","",
    "Source externe : documentation officielle du SPF, sections 1, 2 et 6 :",
    "https://www.philadelphiafed.org/-/media/frbp/assets/surveys-and-data/survey-of-professional-forecasters/spf-documentation.pdf")
  writeLines(text,file.path(output,"bilan.txt"),useBytes=TRUE)
  # Scientific diagnostic plot; all series use the fixed candidate and inputs.
  ragg::agg_png(file.path(output,"variance_diagnosis.png"),width=1850,height=1220,res=160)
  par(mfrow=c(2,2));par(cex=.95,mex=1,family="sans")
  par(mar=c(3,4,2,1),oma=c(4,0,5,0),mgp=c(2.5,.6,0),las=1,bty="l")
  for(v in c("deflator","real_output"))for(h in 1:2) {
    x<-d[d$variable==v&d$horizon==h,];x<-x[order(x$date),]
    yrange<-range(c(0,x$observed,x$raw_bin_log_variance_lower_bound,x$filtered_innovation_variance))
    plot(x$date,x$observed,type="n",ylim=yrange+c(0,.07*diff(yrange)),xlab="",ylab="Variance annuelle (%²)",
      main=paste(c(deflator="Déflateur",real_output="PIB réel")[[v]],paste0(h,"Q")))
    abline(h=axTicks(2),col="#E6EBF0")
    lines(x$date,x$nominal_sigma_squared,col="#A0A8B0",lty=3,lwd=1.5)
    lines(x$date,x$raw_bin_log_variance_lower_bound,col="#C77519",lty=2,lwd=1.7)
    lines(x$date,x$filtered_innovation_variance,col="#2267A8",lwd=2)
    points(x$date,x$observed,pch=16,cex=.6,col="#252B32")
  }
  mtext("Pourquoi les variances courtes sont mal reproduites",side=3,outer=TRUE,line=3.1,cex=1.2,font=2)
  mtext("Points : moments SPF lissés     Bleu : modèle conditionnel à X (états filtrés)",side=3,outer=TRUE,line=1.6,cex=.95)
  mtext("Orange : borne minimale des histogrammes bruts (log)     Gris : min.sigma² du lissage",side=3,outer=TRUE,line=.2,cex=.9)
  mtext("La borne brute n'est pas une variance corrigée. Candidat inchangé ; aucune réestimation.",side=1,outer=TRUE,line=2,cex=.85)
  dev.off()
  invisible(table)
}

if(sys.nframe()==0L){result<-audit_short_variances();report_short_variance_audit(result$output)}
