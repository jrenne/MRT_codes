# Conditional density fits at the paper's dates. No estimation or mixture refit.
source("code/R/JEDC/estimation/setup.R")
source("code/R/JEDC/estimation/parameters.R")
source("code/R/US/deflator_calendar_context.R")
source("code/R/US/deflator_rts_gain.R")

deflator_calendar_cf <- function(ctx,model,state,variable,horizon,known,omega) {
  w<-ctx$calendar_growth_weights(horizon);weights<-numeric(horizon)
  future<-w$relative_quarter>0;weights[w$relative_quarter[future]]<-w$weight[future]
  by<-matrix(0i,model$n,length(omega));bz<-matrix(0i,model$q,length(omega))
  a<-matrix(0i,1,length(omega));gamma<-model$delta.q[,variable]
  for(i in rev(seq_along(weights))) {
    by<-by+outer(gamma,1i*omega*weights[i])
    a<-a+ctx$A_1(model,by,bz)
    b<-ctx$B_1(model,by,bz);by<-b[seq_len(model$n),,drop=FALSE]
    bz<-b[model$n+seq_len(model$q),,drop=FALSE]
  }
  c(exp(a+t(state[seq_len(model$n)])%*%by+t(state[model$n+seq_len(model$q)])%*%bz+
    1i*omega*(known+sum(weights)*model$pi.bar[variable])))
}

deflator_fft_density <- function(cf,width=128,n=8192L) {
  stopifnot(n%%2L==0L)
  positive<-cf(2*pi/width*(0:(n/2L)))
  stopifnot(all(is.finite(positive)),abs(positive[1]-1)<1e-12,max(Mod(positive))<1+1e-9)
  edge<-Mod(tail(positive,1));stopifnot(edge<1e-10)
  spectrum<-c(positive[seq_len(n/2L)],0,Conj(rev(positive[2:(n/2L)])))
  omega<-2*pi/width*c(0:(n/2L-1L),(-n/2L):(-1L))
  x<- -width/2+(0:(n-1L))*width/n
  density<-Re(fft(spectrum*exp(-1i*omega*(-width/2))))/width
  stopifnot(min(density)> -1e-10)
  list(x=x,density=pmax(0,density),raw_density=density,dx=width/n,edge_modulus=edge)
}

plot_deflator_distribution_fit <- function(fit_file,output=NULL,render=TRUE) {
  if(is.null(output))output<-file.path(dirname(fit_file),"distributions_paper_20261127")
  if(dir.exists(output))stop("Choose a fresh output folder.")
  fit<-readRDS(fit_file);hash<-tools::md5sum(fit_file)
  stopifnot(identical(fit$specification$volatility_mode,"no_z5"),fit$model$q==4L,
    length(fit$estimated_parameters)==22L,identical(fit$configuration$horizons,5:8))
  ctx<-deflator_context_from_fit(fit);model<-ctx$make_model(fit$u)
  kf<-ctx$prepare.KF.model(model,ctx$observables);p<-kf$all.parameters
  ss<-list(nu_t=kf$X%*%t(p$mu),H=p$F,N=p$sigma,mu_t=kf$X%*%p$A,
    G=t(p$H),M=p$delta,Sigma_0=kf$P.00,rho_0=kf$xi.00)
  filtered<-ctx$KF_filter_cpp(kf$Y,ss,kf$indic_pos)
  stopifnot(abs(-filtered$loglik+fit$final$sign_penalty+fit$final$cycle_penalty-fit$final$original)<1e-6)
  states<-filtered$W.updated
  support<-deflator_rts_support(model)
  for(i in seq.int(ncol(states)-1L,1L)) {
    J<-deflator_rts_gain(filtered$P.updated[[i]],p$F,filtered$P.predicted[[i+1L]],support)
    states[,i]<-states[,i]+c(J%*%(states[,i+1L]-filtered$W.predicted[,i+1L]))
    states[kf$indic_pos==1L,i]<-ctx$project_positive(states[kf$indic_pos==1L,i],which(kf$indic_pos==1L))
  }
  previous<-readRDS(file.path(dirname(fit_file),"fitted_states.rds"))
  stopifnot(identical(previous$dates,fit$calendar_data$dates),max(abs(previous$states-states))<1e-10)
  # Import only the dated SPF bin definitions; do not execute the audit runner.
  definitions<-as.list(parse("code/R/US/audit_short_variances.R"))
  definition<-Filter(function(x)is.call(x)&&identical(x[[1]],as.name("<-"))&&
    identical(x[[2]],as.name("audit_bin_spec")),definitions)
  stopifnot(length(definition)==1L);eval(definition[[1]],envir=ctx)
  sets<-list(paper_fit=c("1985-10-15","2007-10-15","2017-10-15"),
    low_uncertainty=c("2015-10-15","2016-10-15","2017-10-15"),
    high_uncertainty=c("2020-10-15","2021-10-15","2022-10-15"))
  dates<-sort(unique(as.Date(unlist(sets))));h<-5L
  raw_files<-fit$calendar_data$source_files[1:2]
  raw<-lapply(raw_files,function(path)as.data.frame(readxl::read_excel(path,
    na=c("#N/A","NA","#VALUE!"),col_types="numeric")))
  cache_file<-"data/processed/survey.DATA.US.with.param.xlsx"
  cached<-lapply(1:2,function(j)as.data.frame(readxl::read_excel(cache_file,sheet=j)))
  input_files<-c(fit_file,raw_files,cache_file,
    "code/R/make_figures/make_figure_distributions_deflator.R",
    "code/R/US/deflator_rts_gain.R",file.path(dirname(fit_file),"fitted_states.rds"))
  input_hash<-tools::md5sum(input_files)
  dir.create(output,recursive=TRUE)
  write.csv(data.frame(path=input_files,md5=c(input_hash)),file.path(output,"input_checksums.csv"),row.names=FALSE)
  # Check the inversion convention against a known Gaussian density.
  normal<-deflator_fft_density(function(v)exp(1i*2*v-.5*.7^2*v^2))
  stopifnot(max(abs(normal$density-dnorm(normal$x,2,.7)))<1e-11)
  records<-bins<-checks<-moments<-list();snapshots<-list()
  for(date_text in as.character(dates))for(j in 1:2) {
    date<-as.Date(date_text);index<-match(date,fit$calendar_data$dates)
    stopifnot(!is.na(index));variable<-c("deflator","real_output")[j]
    prefix<-c("SPF.US.","SPF.US.G.")[j];name<-paste0(prefix,h,"Q.beta.")
    known<-fit$calendar_data$offsets[[paste0(name,"pe")]][index]
    cf<-function(omega)deflator_calendar_cf(ctx,model,states[,index],j,h,known,omega)
    main<-deflator_fft_density(cf)
    wide<-deflator_fft_density(cf,width=256,n=16384L)
    stability<-max(abs(main$density-wide$density[match(main$x,wide$x)]))
    stopifnot(stability<1e-8)
    mass<-sum(main$density)*main$dx;mean<-sum(main$x*main$density)*main$dx
    variance<-sum((main$x-mean)^2*main$density)*main$dx
    k3<-sum((main$x-mean)^3*main$density)*main$dx
    w<-ctx$calendar_growth_weights(h);weights<-numeric(h);future<-w$relative_quarter>0
    weights[w$relative_quarter[future]]<-w$weight[future]
    load<-ctx$calendar_cumulant_loadings(model,c(model$delta.q[,j],rep(0,model$q)),weights,
      ctx$make.S.p(model$n),ctx$make.S.p(model$q))
    exact<-c(load$intercepts+t(states[,index])%*%load$loadings)
    exact[1]<-exact[1]+known+sum(weights)*model$pi.bar[j]
    error<-max(abs(c(mean,variance,k3)-exact))
    stopifnot(abs(mass-1)<1e-9,error<1e-6)
    # Reconstruct both histogram and cached smoothing at the SAME target date.
    yr<-as.integer(format(date,"%Y"));quarter<-(as.integer(format(date,"%m"))-1L)%/%3L+1L
    spec<-ctx$audit_bin_spec(variable,date);nb<-length(spec$lower)
    columns<-paste0(c("PRPGDP","PRGDP")[j],nb+seq_len(nb))
    individual<-as.matrix(raw[[j]][raw[[j]]$YEAR==yr&raw[[j]]$QUARTER==quarter,columns])
    individual<-individual[is.finite(individual[,1]),,drop=FALSE]
    stopifnot(nrow(individual)>0)
    probability<-rev(colMeans(individual,na.rm=TRUE)/100)
    stopifnot(all(is.finite(probability)),all(probability>=0),abs(sum(probability)-1)<.01)
    row<-match(date,as.Date(cached[[j]]$date));stopifnot(!is.na(row))
    parameters<-as.numeric(cached[[j]][row,paste0(name,"param",1:5)])
    edges<-spec$edges
    edges[1]<-cached[[j]][[paste0(name,"min.bin")]][row]
    edges[length(edges)]<-cached[[j]][[paste0(name,"max.bin")]][row]
    cdf<-c(0,cumsum(probability));lo<-max(edges[cdf==min(cdf)]);hi<-min(edges[cdf==max(cdf)])
    min_sigma<-max(min(diff(edges))/2,.25)
    reconstructed<-ctx$moments.mixture.PE(parameters,lo,hi,min_sigma,PE=NA)
    observed<-fit$calendar_data$observables[index,paste0(name,c("pe","var","k3rd"))]
    mixture_moments<-c(reconstructed$Mean,reconstructed$Variance,
      reconstructed$Skewness*reconstructed$Variance^1.5)
    mixture_error<-max(abs(mixture_moments-observed))
    if(!is.finite(mixture_error)||mixture_error>1e-7)stop("Mixture reconstruction mismatch: ",variable," ",date_text," ",mixture_error)
    # Tail bins are open in the questionnaire. Finite caps here reproduce the
    # paper's plotting convention; they are never used for model inversion.
    probability_plot<-probability/sum(probability)
    lower<-head(edges,-1);upper<-tail(edges,-1)
    bins[[length(bins)+1L]]<-data.frame(date=date_text,variable=variable,lower=lower,upper=upper,
      probability=probability_plot,density=probability_plot/(upper-lower),
      open_lower=seq_len(nb)==1L,open_upper=seq_len(nb)==nb)
    keep<-main$x>=min(edges)-1&main$x<=max(edges)+1
    x<-main$x[keep]
    records[[length(records)+1L]]<-data.frame(date=date_text,variable=variable,x=x,
      model_density=main$density[keep],mixture_density=ctx$pdf.mixture.PE(x,parameters,lo,hi,min_sigma,PE=NA))
    checks[[length(checks)+1L]]<-data.frame(date=date_text,variable=variable,horizon=h,
      model_mass=mass,minimum_raw_density=min(main$raw_density),fourier_edge_modulus=main$edge_modulus,
      period_doubling_error=stability,numerical_cumulant_error=error,mixture_cumulant_error=mixture_error,
      raw_probability_sum=sum(probability),respondents=nrow(individual))
    moments[[length(moments)+1L]]<-data.frame(date=date_text,variable=variable,horizon=h,
      model_mean=exact[1],survey_mean=observed[1],model_variance=exact[2],survey_variance=observed[2],
      model_k3=exact[3],survey_k3=observed[3])
    snapshots[[paste(date_text,variable)]]<-list(fft=main,state=states[,index],
      known_past=known,mixture_parameters=parameters,mixture_bounds=c(lo,hi),min_sigma=min_sigma)
    message("Density verified: ",date_text," ",variable)
  }
  curves<-do.call(rbind,records);histograms<-do.call(rbind,bins);verification<-do.call(rbind,checks)
  moment_table<-do.call(rbind,moments)
  write.csv(curves,file.path(output,"densities.csv"),row.names=FALSE)
  write.csv(histograms,file.path(output,"histograms.csv"),row.names=FALSE)
  write.csv(verification,file.path(output,"numerical_checks.csv"),row.names=FALSE)
  write.csv(moment_table,file.path(output,"conditional_moments.csv"),row.names=FALSE)
  saveRDS(list(fit_file=fit_file,fit_md5=hash,dates=dates,horizon=h,states=states,
    snapshots=snapshots,sets=sets),file.path(output,"distribution_fits.rds"))
  if(!render) {
    stopifnot(identical(hash,tools::md5sum(fit_file)),identical(input_hash,tools::md5sum(input_files)))
    return(invisible(list(output=output,moments=moment_table,verification=verification)))
  }
  suppressPackageStartupMessages(library(ggplot2))
  quality_note<-if(is.null(fit$calendar_data$measurement_quality))"" else {
    quality<-fit$calendar_data$measurement_quality
    target<-if(identical(quality$moments,c("var","k3rd")))"cumulants 2–3" else "cumulants indiqués"
    paste0("Écarts-types de mesure des ",target," ×",quality$sd_factor,
      " pour les classes ajustées. ")
  }
  make_plot<-function(date_set,title) {
    date_set<-as.character(date_set)
    d<-curves[curves$date%in%date_set,];b<-histograms[histograms$date%in%date_set,]
    levels<-c(rbind(paste(date_set,"deflator"),paste(date_set,"real_output")))
    labels<-c(rbind(paste0(substr(date_set,1,4),"T4 · Déflateur"),paste0(substr(date_set,1,4),"T4 · PIB réel")))
    d$panel<-factor(paste(d$date,d$variable),levels=levels,labels=labels)
    b$panel<-factor(paste(b$date,b$variable),levels=levels,labels=labels)
    lines<-rbind(data.frame(d[c("panel","x")],density=d$model_density,curve="Modèle sans z₅"),
      data.frame(d[c("panel","x")],density=d$mixture_density,curve="SPF · mélange gaussien"))
    ggplot()+geom_rect(data=b,aes(xmin=lower,xmax=upper,ymin=0,ymax=density),
      fill="#DCE3E9",colour="white",linewidth=.35)+
      geom_line(data=lines,aes(x,density,colour=curve,linetype=curve),linewidth=.9)+
      facet_wrap(~panel,ncol=2,scales="free")+
      scale_colour_manual(values=c("Modèle sans z₅"="#BD713C","SPF · mélange gaussien"="#29485F"),
        breaks=c("SPF · mélange gaussien","Modèle sans z₅"),name=NULL)+
      scale_linetype_manual(values=c("Modèle sans z₅"="solid","SPF · mélange gaussien"="dashed"),
        breaks=c("SPF · mélange gaussien","Modèle sans z₅"),name=NULL)+
      scale_y_continuous(expand=expansion(mult=c(0,.07)))+
      labs(title=title,subtitle="Histogrammes SPF et densités conditionnelles · Prévision de l’année suivante, horizon 5Q",
        x="Taux annuel (%)",y="Densité",
        caption=paste0("Modèle à 22 paramètres, Θ initial, sans z₅ · États lissés · Déflateur et PIB réel · Critère : ",
          format(round(fit$final$original,2),decimal.mark=",",big.mark=" ",nsmall=2),".\n",
          "Gris : histogrammes SPF ; pointillés : lissage des enquêtes ; orange : modèle. Classes extrêmes ouvertes représentées avec des bornes finies, comme dans le papier.\n",
          "5Q–8Q, 4Q hors estimation. ",quality_note,"Échelles propres à chaque panneau."))+
      theme_minimal(base_family="Arial",base_size=12)+
      theme(plot.background=element_rect(fill="#FCFDFE",colour=NA),panel.background=element_rect(fill="white",colour=NA),
        plot.title=element_text(size=24,face="bold",colour="#132E46",margin=margin(b=9)),
        plot.subtitle=element_text(colour="#536A7E",margin=margin(b=10)),
        strip.text=element_text(face="bold",hjust=0,size=13,colour="#243F56",margin=margin(b=10,t=8)),
        legend.position="top",legend.justification="left",panel.grid.minor=element_blank(),
        panel.grid.major=element_line(colour="#E9EEF3",linewidth=.3),panel.spacing=grid::unit(1.2,"lines"),
        plot.caption=element_text(hjust=0,size=8.5,colour="#687D8E",margin=margin(t=15)),plot.margin=margin(20,24,18,20))
  }
  titles<-c(paper_fit="Distributions : les trois dates du graphique de fit du papier",
    low_uncertainty="Distributions : les dates de faible incertitude du papier",
    high_uncertainty="Distributions : les dates de forte incertitude du papier")
  for(name in names(sets)) {
    plot<-make_plot(sets[[name]],titles[[name]])
    ggsave(file.path(output,paste0(name,".png")),plot,width=14,height=10.5,dpi=200,device=ragg::agg_png)
    ggsave(file.path(output,paste0(name,".svg")),plot,width=14,height=10.5,device=svglite::svglite)
  }
  writeLines(c("Fit des distributions aux dates du papier : modèle parcimonieux sans z5", "",
    paste("Candidat :",fit_file),paste("Critère :",format(fit$final$original,digits=14)),
    "22 paramètres libres ; Theta initial ; quatre z ; aucune réestimation ni modification du candidat.",
    "Dates du graphique de fit : 1985T4, 2007T4, 2017T4. Dates des figures de données : 2015T4-2017T4 et 2020T4-2022T4.",
    "À chaque enquête T4, horizon 5Q = croissance annuelle moyenne de l'année suivante, avec l'approximation log-linéaire utilisée par les équations de mesure.",
    "États lissés rétrospectifs par le même filtre et le même RTS que les fits de cumulants ; état daté de T3 pour l'enquête T4.",
    "La contribution passée publiée est ajoutée une seule fois comme constante connue, avec les mêmes poids de calendrier.",
    "Les densités du modèle sont obtenues par inversion de sa fonction caractéristique affine exacte conditionnelle à l'état lissé ; elles ne sont pas approchées par une gaussienne.",
    "Les erreurs de mesure des enquêtes ne sont pas ajoutées à la distribution économique ; l'incertitude sur les états et paramètres n'est pas intégrée.",
    "Les histogrammes proviennent des réponses individuelles actualisées dont l'historique a été audité ; les mélanges sont reconstruits depuis les paramètres du cache sans réajustement.",
    "Les classes extrêmes ouvertes sont fermées uniquement pour représenter leurs barres, avec la convention graphique du papier.",
    paste("Écart maximal des moments numériques / formules affines :",max(verification$numerical_cumulant_error)),
    paste("Écart maximal des moments des mélanges reconstruits / cibles :",max(verification$mixture_cumulant_error)),
    paste("Écart maximal après doublement de la fenêtre d'inversion :",max(verification$period_doubling_error)),
    "Les densités sont des fits au candidat sauvegardé ; la convergence de son estimation n'est pas validée."),
    file.path(output,"verification.txt"))
  stopifnot(identical(hash,tools::md5sum(fit_file)),identical(input_hash,tools::md5sum(input_files)))
  print(moment_table);print(verification);message("Figures: ",normalizePath(output))
  invisible(list(output=output,moments=moment_table,verification=verification))
}

if(sys.nframe()==0L)plot_deflator_distribution_fit(Sys.getenv("MRT_DENSITY_FIT",
  "estimates/shared_z4_paired_20261127/control_no_coupling_5min/fit.rds"),
  Sys.getenv("MRT_DENSITY_OUTPUT",unset=NA_character_) |> (function(x)if(is.na(x))NULL else x)())
