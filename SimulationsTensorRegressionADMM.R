
library(rTensor)
vec<-rnorm(300)
lambda<-.3
soft_threshold<-function(vec,lambda){
  inds<-which(vec>lambda)
  null_inds<-which(abs(vec)<lambda)
  inds2<-which(vec<(-1*lambda))
  greater<-vec[inds]
  less<-vec[inds2]
  vec[inds]<-greater-lambda
  vec[null_inds]<-0
  vec[inds2]<-less+lambda
  return(vec)
}
soft_threshold(vec,lambda)

#augmented lagrangian
augmented_lagrangian<- function(y,x,zet,beta,u,rho,lambda){
  r<-rep(0,x@modes[3])
  for(i in 1:x@modes[3]){
    r[i]<-y[i]-innerProd(x[,,i],beta[,,1])
  }
  as.numeric(sum(r*r)+lambda*sum(abs(zet))+t(u)%*%(vec(beta)-zet)+.5*rho*t(vec(beta)-zet)%*%(vec(beta)-zet))
}


#Augmented Lagrangian for scaled ADMM
augmented_lagrangian_2<- function(y,x,zet,beta,omega,rho,lambda){
  r<-rep(0,x@modes[3])
  for(i in 1:x@modes[3]){
    r[i]<-y[i]-innerProd(x[,,i],beta[,,1])
  }
  as.numeric(sum(r*r)+lambda*sum(zet)+.5*rho*t(vec(beta)-zet+omega)%*%(vec(beta)-zet+omega)-(rho/2)*t(omega)%*%omega)
}

#function to generate a give proportion of sparsity in a tensor
generate_sparsity<-function(B,prop){
  inds<-sample(1:length(vec(B)),round(prop*length(vec(B))))
  beta.sparse<-vec(B)
  beta.sparse[inds]<-0
  #put it back into a tensor
  b.array<-array(beta.sparse,dim=B@modes)
  B<-as.tensor(b.array)
  return(B)
}




#convergence Simulation
A <- rTensor::rand_tensor(c(3, 4, 200))
B <- rTensor::rand_tensor(c(3, 4,1))
B<-generate_sparsity(B,.3)

u.init<-rep(1,length(vec(B)))
zet.init<-vec(B)
#augmented_lagrangian(y[1:50],A[,,1:50],zet[,1],B.est,u[,1],rho=.5)

#B.est<-as.tensor(array(beta[,1],B@modes))



# r<-rep(0,A@modes[3])
# for(i in 1:A@modes[3]){
#   r[i]<-y[i]-innerProd(A[,,i],B[,,i])
# }
# sum(r*r)+t(u.init)%*%(vec(B)-zet.init)+.5*.5*t(vec(B)-zet.init)%*%(vec(B)-zet.init)
# t(u.init)%*%(vec(B)-zet.init)
# u
# (vec(B)-zet.init)



#generate from the model

#A@modes[3]
#innerProd(A[,,1],B[,,1])
y<-rep(0,200)

for(i in 1:A@modes[3]){
  y[i]<-innerProd(A[,,i],B[,,1])+rnorm(1)
}
#scalar response
y

#coordinate descent

#regularization parameter for lasso
lambda<-10

#coordinate descent
#store the parameter values for each iteration
omega<-matrix(nrow=12,ncol=100)
zet<-matrix(nrow=12,ncol=100)
beta<-matrix(nrow=12,ncol=100)

#initialize
omega[,1]<-u.init
zet[,1]<-zet.init
beta[,1]<-vec(B)
diff.vec<-rep(0,99)
rho<-.5
# B
# vec(B)
# beta<-rep(0,12)
# B[1,1,1]@data
# for(i in 1:4){
#   for(k in 1:3){
#     B[k,i,1]@data<-beta[(i-1)*3+k]
#   }
# }
# b.mat<-array(beta,c(3,4,1))
# B<-as.tensor(b.mat)


for(j in 2:100){
  for(i in 1:4){
    for (k in 1:3){
      ind<-(i-1)*3+k
      augmented_lagrangian_beta<-function(beta_i){
        #index of the element in the vectorized tensor
        ind<-(i-1)*3+k
        #place the variable to maximize in the correct position
        if(ind==1){
          beta.tmp<-c(beta_i,beta[2:length(vec(B)),j-1])
        }else if(ind==length(vec(B))){
          beta.tmp<-c(beta[1:(ind-1),j],beta_i)
        }else{
          beta.tmp<-c(beta[1:(ind-1),j],beta_i,beta[(ind+1):length(vec(B)),(j-1)])
        }
        #redefine the tensor with the variable in the right location
        b.array<-array(beta.tmp,dim=B@modes)
        B.tens<-as.tensor(b.array)
        augmented_lagrangian_2(y[1:A@modes[3]/2],A[,,1:A@modes[3]/2],zet[,j-1],B.tens,omega[,j-1],rho=.5,lambda=lambda)
        # c(beta[1:(i-1),j],beta_i,beta[(i+1):length(vec(beta)),(j-1)])
        # innerprod(y-innerprod(beta,x),y-innerprod(beta,x))+t(u)innerProd(beta-zet,beta-zet)+.5*t(u)*innerProd(beta-zet,beta-zet)
      }
      beta[ind,j]<-as.numeric(optim(beta[ind,j-1],augmented_lagrangian_beta,method='Brent',lower = -10,upper=10)$par)
    }

  }
  zet[,j]<-soft_threshold(beta[,j]+omega[,j-1], lambda/rho)
  omega[,j]<-omega[,j-1]+beta[,j]-zet[,j]
  diff.vec[j-1]<-sum(abs(beta[,j]-beta[,j-1]))
}
plot(diff.vec,type='l',ylab='L1 norm of difference with previous iter',xlab='iteration',main='Convergence Plot')











#tuning Lambda Simulation
#generate from the model
A <- rTensor::rand_tensor(c(3, 4, 200))
B <- rTensor::rand_tensor(c(3, 4,1))
B<-generate_sparsity(B,.3)
#A@modes[3]
#innerProd(A[,,1],B[,,1])
y<-rep(0,200)

for(i in 1:A@modes[3]){
  y[i]<-innerProd(A[,,i],B[,,1])+rnorm(1)
}
#scalar response
y



#regularization parameter for lasso
lambda<-10

#coordinate descent
#store the parameter values for each iteration
omega<-matrix(nrow=12,ncol=100)
zet<-matrix(nrow=12,ncol=100)
beta<-matrix(nrow=12,ncol=100)

#initialize
omega[,1]<-u.init
zet[,1]<-zet.init
beta[,1]<-vec(B)

rho<-.5
# B
# vec(B)
# beta<-rep(0,12)
# B[1,1,1]@data
# for(i in 1:4){
#   for(k in 1:3){
#     B[k,i,1]@data<-beta[(i-1)*3+k]
#   }
# }
# b.mat<-array(beta,c(3,4,1))
# B<-as.tensor(b.mat)
mse.vec<-rep(0,10)
lambda.vec<-1:10

for(s in 1:10){
  lambda=lambda.vec[s]
  for(j in 2:10){
    for(i in 1:4){
      for (k in 1:3){
        ind<-(i-1)*3+k
        augmented_lagrangian_beta<-function(beta_i){
          #index of the element in the vectorized tensor
          ind<-(i-1)*3+k
          #place the variable to maximize in the correct position
          if(ind==1){
            beta.tmp<-c(beta_i,beta[2:length(vec(B)),j-1])
          }else if(ind==length(vec(B))){
            beta.tmp<-c(beta[1:(ind-1),j],beta_i)
          }else{
            beta.tmp<-c(beta[1:(ind-1),j],beta_i,beta[(ind+1):length(vec(B)),(j-1)])
          }
          #redefine the tensor with the variable in the right location
          #print(beta.tmp)
          b.array<-array(beta.tmp,dim=B@modes)
          B.tens<-as.tensor(b.array)
          #print(B.tens)
          augmented_lagrangian_2(y[1:A@modes[3]/2],A[,,1:A@modes[3]/2],zet[,j-1],B.tens,omega[,j-1],rho=.5,lambda=lambda)
          # c(beta[1:(i-1),j],beta_i,beta[(i+1):length(vec(beta)),(j-1)])
          # innerprod(y-innerprod(beta,x),y-innerprod(beta,x))+t(u)innerProd(beta-zet,beta-zet)+.5*t(u)*innerProd(beta-zet,beta-zet)
        }
        #print(augmented_lagrangian_beta(beta[ind,j-1]))
        beta[ind,j]<-as.numeric(optim(beta[ind,j-1],augmented_lagrangian_beta,method='Brent',lower=-10,upper = 10)$par)
      }

    }
    zet[,j]<-soft_threshold(beta[,j]+omega[,j-1], lambda/rho)
    omega[,j]<-omega[,j-1]+beta[,j]-zet[,j]
  }

  b.tensor<-array(beta[,10],dim=B@modes)
  print(b.tensor)
  B.est<-as.tensor(b.tensor)

  r<-rep(0,50)

  for(i in 1:A@modes[3]/4){
    r[i]<-y[(A@modes[3]/2)+i]-innerProd(A[,,(A@modes[3]/2)+i],B.est[,,1])
  }
  mse.vec[s]<-sqrt((t(r)%*%r)/50)
}

plot(lambda.vec,mse.vec,xlab='lambda',ylab='mse',main='mse vs lambda')



r<-rep(0,50)
for(i in 1:A@modes[3]/4){
  r[i]<-y[(3*A@modes[3]/4)+i]-innerProd(A[,,(3*A@modes[3]/4)+i],B.est[,,1])
}
mse<-sqrt((t(r)%*%r)/50)
mse













#scaling with number of parameters Simulation

p.vec<-c(4,9,12)
q.vec<-c(3,4,9)
times<-rep(0,3)
for( iter in 1:3){
  A <- rTensor::rand_tensor(c(q.vec[iter], p.vec[iter], 200))
  B <- rTensor::rand_tensor(c(q.vec[iter], p.vec[iter],1))
  B<-generate_sparsity(B,.3)

  u.init<-rep(1,length(vec(B)))
  zet.init<-vec(B)
  #augmented_lagrangian(y[1:50],A[,,1:50],zet[,1],B.est,u[,1],rho=.5)

  #B.est<-as.tensor(array(beta[,1],B@modes))



  # r<-rep(0,A@modes[3])
  # for(i in 1:A@modes[3]){
  #   r[i]<-y[i]-innerProd(A[,,i],B[,,i])
  # }
  # sum(r*r)+t(u.init)%*%(vec(B)-zet.init)+.5*.5*t(vec(B)-zet.init)%*%(vec(B)-zet.init)
  # t(u.init)%*%(vec(B)-zet.init)
  # u
  # (vec(B)-zet.init)



  #generate from the model

  #A@modes[3]
  #innerProd(A[,,1],B[,,1])
  y<-rep(0,200)

  for(i in 1:A@modes[3]){
    y[i]<-innerProd(A[,,i],B[,,1])+rnorm(1)
  }
  #scalar response
  y

  #coordinate descent

  #regularization parameter for lasso
  lambda<-10

  #coordinate descent
  #store the parameter values for each iteration
  omega<-matrix(nrow=p.vec[iter]*q.vec[iter],ncol=100)
  zet<-matrix(nrow=p.vec[iter]*q.vec[iter],ncol=100)
  beta<-matrix(nrow=p.vec[iter]*q.vec[iter],ncol=100)

  #initialize
  omega[,1]<-u.init
  zet[,1]<-zet.init
  beta[,1]<-vec(B)
  diff.vec<-rep(0,99)
  rho<-.5
  # B
  # vec(B)
  # beta<-rep(0,12)
  # B[1,1,1]@data
  # for(i in 1:4){
  #   for(k in 1:3){
  #     B[k,i,1]@data<-beta[(i-1)*3+k]
  #   }
  # }
  # b.mat<-array(beta,c(3,4,1))
  # B<-as.tensor(b.mat)
  start.time <- Sys.time()
  print(start.time)
  for(j in 2:10){
    for(i in 1:p.vec[iter]){
      for (k in 1:q.vec[iter]){
        ind<-(i-1)*q.vec[iter]+k
        #print(ind)
        augmented_lagrangian_beta<-function(beta_i){
          #index of the element in the vectorized tensor
          ind<-(i-1)*q.vec[iter]+k
          #place the variable to maximize in the correct position
          if(ind==1){
            beta.tmp<-c(beta_i,beta[2:length(vec(B)),j-1])
          }else if(ind==length(vec(B))){
            beta.tmp<-c(beta[1:(ind-1),j],beta_i)
          }else{
            beta.tmp<-c(beta[1:(ind-1),j],beta_i,beta[(ind+1):length(vec(B)),(j-1)])
          }
          #redefine the tensor with the variable in the right location
          b.array<-array(beta.tmp,dim=B@modes)
          B.tens<-as.tensor(b.array)
          augmented_lagrangian_2(y[1:A@modes[3]/2],A[,,1:A@modes[3]/2],zet[,j-1],B.tens,omega[,j-1],rho=.5,lambda=lambda)
          # c(beta[1:(i-1),j],beta_i,beta[(i+1):length(vec(beta)),(j-1)])
          # innerprod(y-innerprod(beta,x),y-innerprod(beta,x))+t(u)innerProd(beta-zet,beta-zet)+.5*t(u)*innerProd(beta-zet,beta-zet)
        }
        beta[ind,j]<-as.numeric(optim(beta[ind,j-1],augmented_lagrangian_beta,method='Brent',lower = -10,upper=10)$par)
      }

    }
    zet[,j]<-soft_threshold(beta[,j]+omega[,j-1], lambda/rho)
    omega[,j]<-omega[,j-1]+beta[,j]-zet[,j]
    diff.vec[j-1]<-sum(abs(beta[,j]-beta[,j-1]))
  }
  end.time <- Sys.time()
  print(end.time)
  time.taken <- end.time - start.time
  times[iter]<-time.taken

}
times[3]<-times[3]*60
times
plot(p.vec*q.vec,times,xlab='number of parameters',ylab='time taken',main='time taken vs number of parameters')
