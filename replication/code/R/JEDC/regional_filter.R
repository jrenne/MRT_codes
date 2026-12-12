s=readLines('code/R/helpers/kalman_cpp.cpp')
s=s[c(1:15,48:90,388:518)]
i=grep("double det_M_pred =",s)
j=grep("Eigen::MatrixXd Gain =",s)
s[i:j]=''
s[i]='    Eigen::LLT<MatrixXd> fac(M_modif);
    if(fac.info()!=Eigen::Success) stop("invalid covariance");
    double ld=2*fac.matrixLLT().diagonal().array().log().sum();
    Eigen::MatrixXd Gain=fac.solve(G_modif*P_pred).transpose();
    Eigen::VectorXd whiten=fac.matrixL().solve(resid_modif);'
i=grep("Eigen::MatrixXd P_up =",s)
j=grep("for \\(int k = 0; k < n_cycle",s)-1
s[i:j]=''
s[i]='    MatrixXd D=MatrixXd::Identity(n_W,n_W)-Gain*G_modif;
    MatrixXd K=Gain;
    for(int i=0,k=0;i<n_obs;i++) if(bool_na(i)) K.col(k++)*=M_row(i);
    MatrixXd Pc=D*P_pred*D.transpose()+K*K.transpose();
    MatrixXd P_up=0.5*(Pc+Pc.transpose());
    logl+=-0.5*(n_obs_modif*log_two_pi+ld+whiten.squaredNorm())-penalty_neg_t;'
s=sub("double logl = 0.0;", "MatrixXd raw=MatrixXd::Zero(time,n_W);double logl = 0.0;",s,fixed=TRUE)
s=sub("if (indic_pos_z(i) == 1 && W_up(i) < 0)", "raw(t,i)=W_up(i);if (indic_pos_z(i) == 1 && W_up(i) < 0)",s,fixed=TRUE)
s=sub('Named("loglik") = logl,','Named("raw")=raw, Named("loglik") = logl,',s,fixed=TRUE)
s=sub("cycle_indices){","cycle_indices, Eigen::MatrixXd regime){",s,fixed=TRUE)
s=sub("if (indic_pos_z(i) == 1 && W_up(i) < 0)", "if (indic_pos_z(i) == 1 && (regime(t,i)<0 || (regime(t,i)==0 && W_up(i)<0)))",s,fixed=TRUE)
forced=matrix(0,nrow(k$Y),length(k$indic_pos))
Rcpp::sourceCpp(code=paste(s,collapse='\n'),cacheDir=file.path(tempdir(),'MRTregime'),env=environment())
ctx$KF_loglik_cycle_cpp=function(Y,ss,indic_pos_z,cycle_indices){
 f=KF_loglik_cycle_cpp(Y,ss,indic_pos_z,cycle_indices,forced)
 rawTrace<<-c(f$raw[,indic_pos_z==1])
 f
}
