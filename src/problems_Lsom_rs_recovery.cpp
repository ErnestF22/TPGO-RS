#include "problems_Lsom.h"

namespace ROPTLIB
{
    ////////////////////////////////////////RS////////////////////////////////////////
    bool LsomProblem::checkIsStiefelTg(const SomUtils::MatD &m, const SomUtils::MatD &mTg) const
    {
        // For any matrix representative $U \in St(n, p)$, the tangent space of $St(n, p)$ at $U$ is represented by
        // U\transpose \Delta = -\Delta\transpose U
        double diff = (m.transpose() * mTg + mTg.transpose() * m).cwiseAbs().maxCoeff();
        if (!(diff >= 0 && diff < 1e-5))
        {
            ROFL_VAR1("Check failed here")
            // return false; //REMOVE THIS CHECK LATER
        }

        return true;
    }

    bool LsomProblem::checkIsStiefelTg(const SomUtils::VecMatD &m, const SomUtils::VecMatD &mTg) const
    {
        int n = m.size();
        ROFL_ASSERT(n == mTg.size())

        for (int i = 0; i < n; ++i)
        {
            if (!checkIsStiefelTg(m[i], mTg[i]))
                return false;
        }

        return true;
    }

    bool LsomProblem::checkIsStiefelTgNorm(const SomUtils::MatD &m, const SomUtils::MatD &mTg) const
    {
        // For any matrix representative $U \in St(n, p)$, the tangent space of $St(n, p)$ at $U$ is represented by
        // U\transpose \Delta = -\Delta\transpose U
        double diff = (m.transpose() * mTg + mTg.transpose() * m).cwiseAbs().maxCoeff();
        if (!(diff >= 0 && diff < 1e-5))
        {
            ROFL_VAR1("Check failed here")
            return false;
        }

        double mOutNorm = mTg.norm();
        if (!(mOutNorm > 1 - 1e-5 && mOutNorm < 1 + 1e-5, mOutNorm))
        {
            ROFL_VAR1("Check failed here")
            return false;
        }

        return true;
    }

    void LsomProblem::stiefelRandTgNormVector(const SomUtils::MatD &mIn, SomUtils::MatD &mOut) const
    {
        mOut.setIdentity();

        int r = mIn.rows();
        int c = mIn.cols();

        ROFL_ASSERT(r == mOut.rows() && c == mOut.cols());

        // generate random Stiefel element
        Vector tmp = Stiefel(r, c).RandominManifold();
        // tmp.Print("tmp inside stiefelRandTgNormVector()");
        SomUtils::MatD tmpEigVec(SomUtils::MatD::Zero(r * c, 1));
        RoptToEigStiefel(tmp, tmpEigVec); // xEigen is supposed to be a vectorized matrix
        // ROFL_VAR1(tmpEigVec);
        SomUtils::MatD tmpEig = tmpEigVec.reshaped<Eigen::RowMajor>(r, c);
        // ROFL_VAR1(tmpEig);
        SomUtils::MatD tmpProj(SomUtils::MatD::Zero(r, c));
        SomUtils::stiefelTangentProj(mIn, tmpEig, tmpProj);
        // ROFL_VAR1(tmpProj);

        SomUtils::normalizeEucl(tmpProj, mOut);
        // ROFL_VAR1(mOut);

        ROFL_ASSERT(checkIsStiefelTg(mIn, mOut))
    }

    void LsomProblem::stiefelRandTgNormVector(const SomUtils::VecMatD &mIn, SomUtils::VecMatD &mOut) const
    {
        int n = mIn.size();
        ROFL_ASSERT(n == mOut.size());
        std::for_each(mOut.begin(), mOut.end(), [](SomUtils::MatD &x) { //^^^ take argument by reference: LAMBDA FUNCTION
            x.setZero();
        });

        for (int i = 0; i < n; ++i)
        {
            stiefelRandTgNormVector(mIn[i], mOut[i]);
        }
    }

    bool LsomProblem::eigencheckHessianGenproc(const double &lambda,
                                               const SomUtils::VecMatD &xR, const SomUtils::VecMatD &uR,
                                               const SomUtils::MatD &xT, const SomUtils::MatD &uT,
                                               const SomUtils::MatD &xLambdas, const SomUtils::MatD &uLambdas,
                                               double thr) const
    {
        // if ~exist('thr','var')
        //     thr = 1e-3;
        // end

        // hessV = [matStackH(hess_fun_han(v).R), hess_fun_han(v).T];

        // OBS. TODO: These vectorizations can probably be done faster as elements order is not really important
        SomUtils::VecMatD rhR(sz_.n_, SomUtils::MatD::Zero(xR[0].rows(), xR[0].cols()));
        SomUtils::MatD rhT(SomUtils::MatD::Zero(xT.rows(), xT.cols()));
        SomUtils::MatD rhLambdas(SomUtils::MatD::Zero(xLambdas.rows(), xLambdas.cols()));
        hessGenprocEigen(xR, uR, xT, uT, xLambdas, uLambdas, rhR, rhT, rhLambdas);

        int fullRotsSz = sz_.n_ * sz_.p_ * sz_.d_; // TODO: class function for this
        SomUtils::MatD rhRvec(SomUtils::MatD::Zero(fullRotsSz, 1));
        int fullIdx = 0;
        for (int i = 0; i < sz_.n_; ++i)
        {
            for (int j = 0; j < sz_.d_; ++j)
            {
                for (int k = 0; k < sz_.p_; ++k)
                {
                    rhRvec(fullIdx, 0) = rhR[i](k, j);
                    fullIdx++;
                }
            }
        }
        int fullTranslSz = sz_.n_ * sz_.p_; // TODO: class member function for this
        SomUtils::MatD rhTvec(SomUtils::MatD::Zero(fullTranslSz, 1));
        fullIdx = 0; //!! resetting fullIdx
        for (int j = 0; j < sz_.n_; ++j)
        {
            for (int k = 0; k < sz_.p_; ++k)
            {
                rhTvec(fullIdx, 0) = rhT(k, j);
                fullIdx++;
            }
        }
        auto rhLambdasVec = rhLambdas; // just to have consistent naming (Lambdas is already a vector)

        Eigen::VectorXd hessV(rhRvec.size() + rhTvec.size() + rhLambdasVec.size());
        hessV << rhRvec, rhTvec, rhLambdasVec;

        // uFull = [matStackH(v.R), v.T];
        SomUtils::MatD uRvec(SomUtils::MatD::Zero(fullRotsSz, 1));
        fullIdx = 0;
        for (int i = 0; i < sz_.n_; ++i)
        {
            for (int j = 0; j < sz_.d_; ++j)
            {
                for (int k = 0; k < sz_.p_; ++k)
                {
                    uRvec(fullIdx, 0) = uR[i](k, j);
                    fullIdx++;
                }
            }
        }
        SomUtils::MatD uTvec(SomUtils::MatD::Zero(fullTranslSz, 1));
        fullIdx = 0; //!! resetting fullIdx
        for (int j = 0; j < sz_.n_; ++j)
        {
            for (int k = 0; k < sz_.p_; ++k)
            {
                uTvec(fullIdx, 0) = uT(k, j);
                fullIdx++;
            }
        }
        auto uLambdasVec = uLambdas; // just to have consistent naming (Lambdas is already a vector)

        Eigen::VectorXd uFull(uRvec.size() + uTvec.size() + uLambdasVec.size());
        uFull << uRvec, uTvec, uLambdasVec;

        // diff = norm((lambda)*uFull(:) - hessV(:),'inf');
        double diff = (lambda * uFull - hessV).lpNorm<Eigen::Infinity>();

        // if diff < thr
        //     fprintf("%g is a GENPROC eigenvalue\n", lambda);
        //     eig_bool = boolean(1);
        // else
        //     fprintf("%g is NOT a GENPROC eigenvalue: diff %g > thr\n", ...
        //         lambda, diff);
        //     eig_bool = boolean(0);
        // end

        if (diff < thr)
        {
            ROFL_VAR2(lambda, " is a GENPROC eigenvalue\n");
            return true;
        }
        else
        {
            ROFL_VAR5(lambda, " is NOT a GENPROC eigenvalue: diff ", diff, " > thr ", thr);
            // return false;
        }

        return false;
    }

    bool LsomProblem::eigencheckHessianGenprocShifted(const double &lambda,
                                                      const SomUtils::VecMatD &xR, const SomUtils::VecMatD &uR,
                                                      const SomUtils::MatD &xT, const SomUtils::MatD &uT,
                                                      const SomUtils::MatD &xLambdas, const SomUtils::MatD &uLambdas,
                                                      double mu, double thr) const
    {
        // if ~exist('thr','var')
        //     thr = 1e-3;
        // end

        // hessV = [matStackH(hess_fun_han(v).R), hess_fun_han(v).T];

        // OBS. TODO: These vectorizations can probably be done faster as elements order is not really important
        SomUtils::VecMatD rhR(sz_.n_, SomUtils::MatD::Zero(xR[0].rows(), xR[0].cols()));
        SomUtils::MatD rhT(SomUtils::MatD::Zero(xT.rows(), xT.cols()));
        SomUtils::MatD rhLambdas(SomUtils::MatD::Zero(xLambdas.rows(), xLambdas.cols()));
        hessGenprocEigenShifted(xR, uR, xT, uT, xLambdas, uLambdas, mu, rhR, rhT, rhLambdas);

        int fullRotsSz = sz_.n_ * sz_.p_ * sz_.d_; // TODO: class function for this
        SomUtils::MatD rhRvec(SomUtils::MatD::Zero(fullRotsSz, 1));
        int fullIdx = 0;
        for (int i = 0; i < sz_.n_; ++i)
        {
            for (int j = 0; j < sz_.d_; ++j)
            {
                for (int k = 0; k < sz_.p_; ++k)
                {
                    rhRvec(fullIdx, 0) = rhR[i](k, j);
                    fullIdx++;
                }
            }
        }
        int fullTranslSz = sz_.n_ * sz_.p_; // TODO: class member function for this
        SomUtils::MatD rhTvec(SomUtils::MatD::Zero(fullTranslSz, 1));
        fullIdx = 0; //!! resetting fullIdx
        for (int j = 0; j < sz_.n_; ++j)
        {
            for (int k = 0; k < sz_.p_; ++k)
            {
                rhTvec(fullIdx, 0) = rhT(k, j);
                fullIdx++;
            }
        }
        auto rhLambdasVec = rhLambdas; // just to have consistent naming (Lambdas is already a vector)

        Eigen::VectorXd hessV(rhRvec.size() + rhTvec.size() + rhLambdas.size());
        hessV << rhRvec, rhTvec, rhLambdasVec;

        // uFull = [matStackH(v.R), v.T];
        SomUtils::MatD uRvec(SomUtils::MatD::Zero(fullRotsSz, 1));
        fullIdx = 0;
        for (int i = 0; i < sz_.n_; ++i)
        {
            for (int j = 0; j < sz_.d_; ++j)
            {
                for (int k = 0; k < sz_.p_; ++k)
                {
                    uRvec(fullIdx, 0) = uR[i](k, j);
                    fullIdx++;
                }
            }
        }
        SomUtils::MatD uTvec(SomUtils::MatD::Zero(fullTranslSz, 1));
        fullIdx = 0; //!! resetting fullIdx
        for (int j = 0; j < sz_.n_; ++j)
        {
            for (int k = 0; k < sz_.p_; ++k)
            {
                uTvec(fullIdx, 0) = uT(k, j);
                fullIdx++;
            }
        }
        auto uLambdasVec = uLambdas; // just to have consistent naming (Lambdas is already a vector)

        Eigen::VectorXd uFull(uRvec.size() + uTvec.size() + uLambdasVec.size());
        uFull << uRvec, uTvec, uLambdas;

        // diff = norm((lambda)*uFull(:) - hessV(:),'inf');
        double diff = (lambda * uFull - hessV).lpNorm<Eigen::Infinity>();

        // if diff < thr
        //     fprintf("%g is a GENPROC eigenvalue\n", lambda);
        //     eig_bool = boolean(1);
        // else
        //     fprintf("%g is NOT a GENPROC eigenvalue: diff %g > thr\n", ...
        //         lambda, diff);
        //     eig_bool = boolean(0);
        // end

        if (diff < thr)
        {
            ROFL_VAR2(lambda, " is a GENPROC eigenvalue\n");
            return true;
        }
        else
        {
            ROFL_VAR5(lambda, " is NOT a GENPROC eigenvalue: diff ", diff, " > thr ", thr);
            // return false;
        }

        return false;
    }

    void LsomProblem::lsomPimFunctionGenproc(const SomUtils::VecMatD &xR, const SomUtils::MatD &xT, const SomUtils::MatD &xLambdas,
                                             const SomUtils::VecMatD &uR, const SomUtils::MatD &uT, const SomUtils::MatD &uLambdas,
                                             double &lambdaMax,
                                             SomUtils::VecMatD &uOutR, SomUtils::MatD &uOutT, SomUtils::MatD &uOutLambdas,
                                             double thresh) const
    {
        ROFL_VAR1("Running lsomPimFunctionGenproc()")

        // Note: normalization is done across entire ProdMani vector through simple eucl. metric

        // % % R iterative_change = 1e+6;
        // xR = x_start.R;
        // xT = x_start.T;
        // xfull = [ matStackH(x_start.R), x_start.T ];

        int staircaseLevel = xT.rows();
        ROFL_VAR1(staircaseLevel);

        int fullSz = sz_.n_ * staircaseLevel * sz_.d_ + sz_.n_ * staircaseLevel + numEdges_; // TODO: check whether class member fullSz_ is already this

        SomUtils::MatD uRhStacked(SomUtils::MatD::Zero(staircaseLevel, sz_.d_ * sz_.n_));
        // ROFL_VAR1("hstack call from here");
        SomUtils::hstack(uR, uRhStacked);
        // ROFL_VAR1(uRhStacked);

        SomUtils::MatD uTcopy = uT; // useful for keeping const in function params
        // ROFL_VAR1(uTcopy);

        SomUtils::MatD uLambdasCopy = uLambdas; // useful for keeping const in function params
        // ROFL_VAR1(uLambdasCopy);

        SomUtils::MatD uFull(SomUtils::MatD::Zero(fullSz, 1));
        int rotsVecSz = sz_.n_ * staircaseLevel * sz_.d_;
        int translVecSz = sz_.n_ * staircaseLevel;
        uFull.block(0, 0, rotsVecSz, 1) = uRhStacked.reshaped<Eigen::ColMajor>(rotsVecSz, 1);
        uFull.block(rotsVecSz, 0, translVecSz, 1) = uTcopy.reshaped<Eigen::ColMajor>(translVecSz, 1);
        uFull.block(rotsVecSz + translVecSz, 0, numEdges_, 1) = uLambdasCopy;
        // ROFL_VAR1(uFullHst);

        // iteration_num = 0;
        int iterationNum = 0;
        // while (iteration_num < 2500)
        //     % &&(abs(iterative_change) > thresh)
        //      iteration_num = iteration_num + 1;
        //      x_prev_R = xR;
        //      x_prev_T = xT;
        //      xfull_prev = [ matStackH(x_prev_R), x_prev_T ];
        //      norm_RT = norm(xfull);
        //      x.R = xR / norm_RT;
        //      x.T = xT / norm_RT;
        //      fx = f(x);
        //      xR = -fx.R;
        //      xT = -fx.T;
        //      xfull = [ matStackH(xR), xT ];
        //      iterative_change = max(normalization_fun(xfull_prev - xfull), [], "all");
        // end
        SomUtils::MatD uRprevHst(SomUtils::MatD::Zero(staircaseLevel, sz_.d_ * sz_.n_));
        SomUtils::MatD uTprev(SomUtils::MatD::Zero(staircaseLevel, sz_.n_));
        SomUtils::MatD uLambdasPrev(SomUtils::MatD::Zero(numEdges_, 1));
        while (iterationNum < pimMaxIterations_) // && iterativeChange < 1e-3
        {
            // ROFL_VAR1(iterationNum);
            iterationNum++;

            // 1
            uRprevHst = uRhStacked;
            // ROFL_VAR1(uRprevHst);

            uTprev = uTcopy;
            // ROFL_VAR1(uTprev);

            uLambdasPrev = uLambdasCopy;
            // ROFL_VAR1(uLambdasPrev);

            // 2
            SomUtils::MatD uFullPrev(SomUtils::MatD::Zero(fullSz, 1));
            uFullPrev.block(0, 0, rotsVecSz, 1) = uRprevHst.reshaped<Eigen::ColMajor>(rotsVecSz, 1);
            uFullPrev.block(rotsVecSz, 0, translVecSz, 1) = uTprev.reshaped<Eigen::ColMajor>(translVecSz, 1);
            uFullPrev.block(rotsVecSz + translVecSz, 0, numEdges_, 1) = uLambdasPrev;
            // ROFL_VAR1(uFullHstPrev);

            // 3
            double normRTLambdas = uFull.norm();
            // ROFL_VAR1(normRT);

            // 4
            uRhStacked /= normRTLambdas;
            uTcopy /= normRTLambdas;
            uLambdasCopy /= normRTLambdas;

            SomUtils::VecMatD uRunstackedTmp(sz_.n_, SomUtils::MatD::Zero(staircaseLevel, sz_.d_));
            SomUtils::unStackH(uRhStacked, uRunstackedTmp);

            // 5
            SomUtils::VecMatD uRunstackedOutTmp(sz_.n_, SomUtils::MatD::Zero(staircaseLevel, sz_.d_));
            SomUtils::MatD uTout(SomUtils::MatD::Zero(staircaseLevel, sz_.n_));
            SomUtils::MatD uLambdasOut(SomUtils::MatD::Zero(numEdges_, 1));
            // ROFL_VAR1("hessGenprocEigen call from here");
            hessGenprocEigen(xR, uRunstackedTmp, xT, uTcopy, xLambdas, uLambdasCopy, uRunstackedOutTmp, uTout, uLambdasOut);
            // ROFL_VAR1("End of hessGenprocEigen call from here");

            // 6
            std::for_each(uRunstackedOutTmp.begin(), uRunstackedOutTmp.end(), [](SomUtils::MatD &x) { //^^^ take argument by reference: LAMBDA FUNCTION
                x *= -1;
            });
            uTcopy = -uTout;
            uLambdasCopy = -uLambdasOut;

            // 7
            // ROFL_VAR1("hstack call from here");
            SomUtils::hstack(uRunstackedOutTmp, uRhStacked);
            uFull.block(0, 0, rotsVecSz, 1) = uRhStacked.reshaped<Eigen::ColMajor>(rotsVecSz, 1);
            uFull.block(rotsVecSz, 0, translVecSz, 1) = uTcopy.reshaped<Eigen::ColMajor>(translVecSz, 1);
            uFull.block(rotsVecSz + translVecSz, 0, numEdges_, 1) = uLambdasCopy;
            // ROFL_VAR1(uFullHst);

            //      iterative_change = max(normalization_fun(xfull_prev - xfull), [], "all");
            double iterativeChange = (uFullPrev - uFull).cwiseAbs().maxCoeff(); // TODO: atm
            // ROFL_VAR2(iterationNum, iterativeChange);
        }

        // 1
        // norm_RT_max = norm([ matStackH(x.R), x.T ]);
        double normRTLambdasMax = uFull.norm();

        // 2
        // x_max.R = x.R / norm_RT_max;
        // x_max.T = x.T / norm_RT_max;
        uFull /= normRTLambdasMax;

        // 3
        // f_x_max = f(x_max);
        SomUtils::VecMatD uRunstacked(sz_.n_, SomUtils::MatD::Zero(staircaseLevel, sz_.d_));
        SomUtils::unStackH(uRhStacked / normRTLambdasMax, uRunstacked, sz_.d_);
        SomUtils::VecMatD fxRunstackedOut(sz_.n_, SomUtils::MatD::Zero(staircaseLevel, sz_.d_));

        SomUtils::MatD uTout1(SomUtils::MatD::Zero(staircaseLevel, sz_.n_));
        SomUtils::MatD uLambdasOut1(SomUtils::MatD::Zero(numEdges_, 1));

        ROFL_VAR1("hessGenprocEigen call from here");
        hessGenprocEigen(xR, uRunstacked, xT, uTcopy / normRTLambdasMax, xLambdas, uLambdasCopy / normRTLambdasMax, fxRunstackedOut, uTout1, uLambdasOut1);
        ROFL_VAR1("End of hessGenprocEigen call from here");

        // 4
        SomUtils::MatD vecR(SomUtils::MatD::Zero(sz_.d_ * staircaseLevel * sz_.n_, 1));
        vectorizeR(uRunstacked, vecR);
        SomUtils::MatD vecFxR(SomUtils::MatD::Zero(sz_.d_ * staircaseLevel * sz_.n_, 1));
        vectorizeR(fxRunstackedOut, vecFxR);
        // lambda_max = x_max.R( :) ' * f_x_max.R(:) + x_max.T(:)' * f_x_max.T( :);
        auto lmax = vecR.transpose() * vecFxR +
                    uTout1.reshaped<Eigen::ColMajor>(1, staircaseLevel * sz_.n_) * (uTcopy / normRTLambdasMax).reshaped<Eigen::ColMajor>(staircaseLevel * sz_.n_, 1) +
                    uLambdasOut1.reshaped<Eigen::ColMajor>(1, numEdges_) * (uLambdasCopy / normRTLambdasMax).reshaped<Eigen::ColMajor>(numEdges_, 1);
        ROFL_VAR1(lmax)
        lambdaMax = lmax(0, 0); // lmax is supposedly a scalar

        // 5
        // full_xmax = [ matStackH(x_max.R), x_max.T ];
        auto uFullRhSt = uFull.block(0, 0, rotsVecSz, 1).reshaped<Eigen::ColMajor>(staircaseLevel, sz_.d_ * sz_.n_);
        SomUtils::unStackH(uFullRhSt, uOutR, sz_.d_);
        uOutT = uFull.block(rotsVecSz, 0, translVecSz, 1).reshaped<Eigen::ColMajor>(staircaseLevel, sz_.n_);
        uOutLambdas = uFull.block(rotsVecSz + translVecSz, 0, numEdges_, 1);

        // 6
        // lambda_max = lambda_max / sum(stiefel_metric([], full_xmax( :), full_xmax( :)));
        lambdaMax /= uFull.norm();
    }

    void LsomProblem::lsomPimFunctionGenprocShifted(const SomUtils::VecMatD &xR, const SomUtils::MatD &xT, const SomUtils::MatD &xLambdas,
                                                    const SomUtils::VecMatD &uR, const SomUtils::MatD &uT, const SomUtils::MatD &uLambdas,
                                                    double mu,
                                                    double &lambdaMax,
                                                    SomUtils::VecMatD &uOutR, SomUtils::MatD &uOutT, SomUtils::MatD &uOutLambdas,
                                                    double thresh) const
    {
        ROFL_VAR1("Running lsomPimFunctionGenprocShifted()")
        // Note: normalization is done across entire ProdMani vector through simple eucl. metric

        // % % R iterative_change = 1e+6;
        // xR = x_start.R;
        // xT = x_start.T;
        // xfull = [ matStackH(x_start.R), x_start.T ];

        int staircaseLevel = xT.rows();

        int fullSz = sz_.n_ * staircaseLevel * sz_.d_ + sz_.n_ * staircaseLevel + numEdges_;

        SomUtils::MatD uRhStacked(SomUtils::MatD::Zero(staircaseLevel, sz_.d_ * sz_.n_));
        // ROFL_VAR1("hstack call from here");
        SomUtils::hstack(uR, uRhStacked);

        SomUtils::MatD uTcopy = uT; // useful for keeping const in function params

        SomUtils::MatD uLambdasCopy = uLambdas; // useful for keeping const in function params

        SomUtils::MatD uFull(SomUtils::MatD::Zero(fullSz, 1));
        int rotsVecSz = sz_.n_ * staircaseLevel * sz_.d_;
        int translVecSz = sz_.n_ * staircaseLevel;
        uFull.block(0, 0, rotsVecSz, 1) = uRhStacked.reshaped<Eigen::ColMajor>(rotsVecSz, 1);
        uFull.block(rotsVecSz, 0, translVecSz, 1) = uTcopy.reshaped<Eigen::ColMajor>(translVecSz, 1);
        uFull.block(rotsVecSz + translVecSz, 0, numEdges_, 1) = uLambdasCopy;
        // iteration_num = 0;
        int iterationNum = 0;
        // while (iteration_num < 2500)
        //     % &&(abs(iterative_change) > thresh)
        //      iteration_num = iteration_num + 1;
        //      x_prev_R = xR;
        //      x_prev_T = xT;
        //      xfull_prev = [ matStackH(x_prev_R), x_prev_T ];
        //      norm_RT = norm(xfull);
        //      x.R = xR / norm_RT;
        //      x.T = xT / norm_RT;
        //      fx = f(x);
        //      xR = -fx.R;
        //      xT = -fx.T;
        //      xfull = [ matStackH(xR), xT ];
        //      iterative_change = max(normalization_fun(xfull_prev - xfull), [], "all");
        // end
        SomUtils::MatD uRprevHst(SomUtils::MatD::Zero(staircaseLevel, sz_.d_ * sz_.n_));
        SomUtils::MatD uTprev(SomUtils::MatD::Zero(staircaseLevel, sz_.n_));
        SomUtils::MatD uLambdasPrev(SomUtils::MatD::Zero(numEdges_, 1));
        while (iterationNum < pimMaxIterations_) // && iterativeChange < 1e-3
        {
            iterationNum++;
            uRprevHst = uRhStacked;
            uTprev = uTcopy;
            uLambdasPrev = uLambdasCopy;

            SomUtils::MatD uFullPrev(SomUtils::MatD::Zero(fullSz, 1));
            uFullPrev.block(0, 0, rotsVecSz, 1) = uRprevHst.reshaped<Eigen::ColMajor>(rotsVecSz, 1);
            uFullPrev.block(rotsVecSz, 0, translVecSz, 1) = uTprev.reshaped<Eigen::ColMajor>(translVecSz, 1);
            uFullPrev.block(rotsVecSz + translVecSz, 0, numEdges_, 1) = uLambdasPrev;

            double normRTLambdas = uFull.norm();
            uRhStacked /= normRTLambdas;
            uTcopy /= normRTLambdas;
            uLambdasCopy /= normRTLambdas;

            SomUtils::VecMatD uRunstackedTmp(sz_.n_, SomUtils::MatD::Zero(staircaseLevel, sz_.d_));
            SomUtils::unStackH(uRhStacked, uRunstackedTmp);

            SomUtils::VecMatD uRunstackedOutTmp(sz_.n_, SomUtils::MatD::Zero(staircaseLevel, sz_.d_));
            SomUtils::MatD uTout(SomUtils::MatD::Zero(staircaseLevel, sz_.n_));
            SomUtils::MatD uLambdasOut(SomUtils::MatD::Zero(numEdges_, 1));
            hessGenprocEigenShifted(xR, uRunstackedTmp, xT, uTcopy, xLambdas, uLambdasCopy, mu, uRunstackedOutTmp, uTout, uLambdasOut);

            std::for_each(uRunstackedOutTmp.begin(), uRunstackedOutTmp.end(), [](SomUtils::MatD &x) { //^^^ take argument by reference: LAMBDA FUNCTION
                x *= -1;
            });
            uTcopy = -uTout;
            uLambdasCopy = -uLambdasOut;

            // ROFL_VAR1("hstack call from here");
            SomUtils::hstack(uRunstackedOutTmp, uRhStacked);
            uFull.block(0, 0, rotsVecSz, 1) = uRhStacked.reshaped<Eigen::ColMajor>(rotsVecSz, 1);
            uFull.block(rotsVecSz, 0, translVecSz, 1) = uTcopy.reshaped<Eigen::ColMajor>(translVecSz, 1);
            uFull.block(rotsVecSz + translVecSz, 0, numEdges_, 1) = uLambdasCopy;

            //      iterative_change = max(normalization_fun(xfull_prev - xfull), [], "all");
            double iterativeChange = (uFullPrev - uFull).cwiseAbs().maxCoeff(); // TODO: atm unused
            // ROFL_VAR2(iterationNum, iterativeChange);
        }

        // norm_RT_max = norm([ matStackH(x.R), x.T ]);
        double normRTLambdasMax = uFull.norm();

        // x_max.R = x.R / norm_RT_max;
        // x_max.T = x.T / norm_RT_max;
        uFull /= normRTLambdasMax;

        // f_x_max = f(x_max);
        SomUtils::VecMatD uRunstacked(sz_.n_, SomUtils::MatD::Zero(staircaseLevel, sz_.d_));
        SomUtils::unStackH(uRhStacked / normRTLambdasMax, uRunstacked, sz_.d_);
        SomUtils::VecMatD fxRunstackedOut(sz_.n_, SomUtils::MatD::Zero(staircaseLevel, sz_.d_));

        SomUtils::MatD uTout1(SomUtils::MatD::Zero(staircaseLevel, sz_.n_));

        SomUtils::MatD uLambdasOut1(SomUtils::MatD::Zero(numEdges_, 1));

        hessGenprocEigenShifted(xR, uRunstacked, xT, uTcopy / normRTLambdasMax, xLambdas, uLambdasCopy / normRTLambdasMax,
                                mu, fxRunstackedOut, uTout1, uLambdasOut1);

        // % lambda_max_R = sum(stiefel_metric([], (x_max.R), f_x_max.R)) / ... % sum(stiefel_metric([], x_max.R, x_max.R));
        // % lambda_max_T = sum(stiefel_metric([], (x_max.T), f_x_max.T)) / ... % sum(stiefel_metric([], x_max.T, x_max.T));

        SomUtils::MatD vecR(SomUtils::MatD::Zero(sz_.d_ * staircaseLevel * sz_.n_, 1));
        vectorizeR(uRunstacked, vecR);
        SomUtils::MatD vecFxR(SomUtils::MatD::Zero(sz_.d_ * staircaseLevel * sz_.n_, 1));
        vectorizeR(fxRunstackedOut, vecFxR);

        // lambda_max = x_max.R( :) ' * f_x_max.R(:) + x_max.T(:)' * f_x_max.T( :);
        auto lmax = vecR.transpose() * vecFxR +
                    uTout1.reshaped<Eigen::ColMajor>(1, staircaseLevel * sz_.n_) * (uTcopy / normRTLambdasMax).reshaped<Eigen::ColMajor>(staircaseLevel * sz_.n_, 1) +
                    uLambdasOut1.reshaped<Eigen::ColMajor>(1, numEdges_) * (uLambdasCopy / normRTLambdasMax).reshaped<Eigen::ColMajor>(numEdges_, 1);
        lambdaMax = lmax(0, 0);

        // full_xmax = [ matStackH(x_max.R), x_max.T ];
        auto uFullRhSt = uFull.block(0, 0, rotsVecSz, 1).reshaped<Eigen::ColMajor>(staircaseLevel, sz_.d_ * sz_.n_);
        SomUtils::unStackH(uFullRhSt, uOutR, sz_.d_);
        uOutT = uFull.block(rotsVecSz, 0, translVecSz, 1).reshaped<Eigen::ColMajor>(staircaseLevel, sz_.n_);
        uOutLambdas = uFull.block(rotsVecSz + translVecSz, 0, numEdges_, 1);

        // lambda_max = lambda_max / sum(stiefel_metric([], full_xmax( :), full_xmax( :)));
        lambdaMax /= uFull.norm();
    }

    void LsomProblem::lsomPimHessianGenprocSmall(double thresh, const SomUtils::VecMatD &R, const SomUtils::MatD &T) const
    {
        // Implement later if needed for debug
    }

    void LsomProblem::lsomPimHessianGenprocEigen(double thresh,
                                                 const SomUtils::VecMatD &R, const SomUtils::MatD &T, const SomUtils::MatD &Lambdas,
                                                 Vector &Y0, double &lambdaPimOut,
                                                 SomUtils::VecMatD &vPimRout, SomUtils::MatD &vPimTout, SomUtils::MatD &vPimLambdasOut,
                                                 bool armijo) const
    {
        // [Y_star, lambda, v] = rsom_pim_hessian_genproc( ...
        //     X, problem_struct_next, thr);
        // disp("v") // %just to remove unused variable warning
        // disp(v)
        // if lambda > 0
        //     disp("R, T eigenvals > 0: exiting staircase")
        // break;

        /////////////////////////////////////////////////////
        // if ~exist('thresh', 'var')
        //     thresh = 1e-6;
        // end

        // Rnext = cat_zero_rows_3d_array(X.R);
        // Tnext = cat_zero_row(X.T);
        // Xnext.R = Rnext;
        // Xnext.T = Tnext;
        // rhess_fun_han = @(u) hess_genproc(Xnext,u,problem_struct_next);
        int staircaseNextStepLevel = T.rows() + 1; // T rows get increased hereafter
        ROFL_VAR1(staircaseNextStepLevel);
        SomUtils::VecMatD Rnext(sz_.n_, SomUtils::MatD::Zero(staircaseNextStepLevel, sz_.d_));
        SomUtils::catZeroRow3dArray(R, Rnext);
        SomUtils::MatD Tnext(SomUtils::MatD::Zero(staircaseNextStepLevel, sz_.n_));
        SomUtils::catZeroRow(T, Tnext);

        SomUtils::MatD LambdasNext(SomUtils::MatD::Zero(numEdges_, 1));
        LambdasNext = Lambdas;

        // stiefel_normalize_han = @(x) x./ (norm(x(:))); //Note: this is basically eucl_normalize_han

        // u_start.R = stiefel_randTangentNormVector(Rnext);
        SomUtils::VecMatD RnextTg(sz_.n_, SomUtils::MatD::Zero(staircaseNextStepLevel, sz_.d_));
        stiefelRandTgNormVector(Rnext, RnextTg);
        // u_start.R = stiefel_normalize(Rnext, u_start.R);
        SomUtils::VecMatD RnextTgNorm(sz_.n_, SomUtils::MatD::Zero(staircaseNextStepLevel, sz_.d_));
        SomUtils::normalizeEucl(RnextTg, RnextTgNorm);

        // u_start.T = rand(size(Tnext));
        auto TnextTg = SomUtils::MatD::Random(staircaseNextStepLevel, sz_.n_);
        // u_start.T = stiefel_normalize_han(u_start.T);
        SomUtils::MatD TnextTgNorm(SomUtils::MatD::Zero(staircaseNextStepLevel, sz_.n_));
        SomUtils::normalizeEucl(TnextTg, TnextTgNorm);

        auto LambdasNextTg = SomUtils::MatD::Random(numEdges_, 1);
        // u_start.T = stiefel_normalize_han(u_start.T);
        SomUtils::MatD LambdasNextTgNorm(SomUtils::MatD::Zero(numEdges_, 1));
        SomUtils::normalizeEucl(LambdasNextTg, LambdasNextTgNorm);

        // [lambda_pim, v_pim] = pim_function_genproc(rhess_fun_han, u_start, stiefel_normalize_han, thresh);
        // disp('Difference between lambda*v_max and H(v_max) should be in the order of the tolerance:')
        double lambdaPim = 1e+6;
        SomUtils::VecMatD vPimR(sz_.n_, SomUtils::MatD::Zero(staircaseNextStepLevel, sz_.d_));
        SomUtils::MatD vPimT(SomUtils::MatD::Zero(staircaseNextStepLevel, sz_.n_));
        SomUtils::MatD vPimLambdas(SomUtils::MatD::Zero(numEdges_, 1));

        lsomPimFunctionGenproc(Rnext, Tnext, LambdasNext,
                               RnextTgNorm, TnextTgNorm, LambdasNextTgNorm,
                               lambdaPim, vPimR, vPimT, vPimLambdas);
        std::cout << "Difference between lambda_pim_after_shift*v_pim_after_shift"
                  << " and H_SH(v_pim_after_shift) should be in the order of the tolerance:" << std::endl;
        eigencheckHessianGenproc(lambdaPim, Rnext, vPimR, Tnext, vPimT, LambdasNext, vPimLambdas);

        // if lambda_pim>0
        double highestNormEigenval = 1e+6;
        SomUtils::VecMatD vPimRshift(sz_.n_, SomUtils::MatD::Zero(staircaseNextStepLevel, sz_.d_));
        SomUtils::MatD vPimTshift(SomUtils::MatD::Zero(staircaseNextStepLevel, sz_.n_));
        SomUtils::MatD vPimLambdasShift(SomUtils::MatD::Zero(numEdges_, 1));
        if (lambdaPim > 0)
        {
            std::cout << "lambdaPim " << lambdaPim << std::endl;
            double mu = 1.1 * lambdaPim;

            //     rhess_shifted_fun_han = @(u) hess_genproc_shifted(Xnext,u,mu,problem_struct_next);

            //     // %run shifted power iteration
            //     u_start_second_iter.R = stiefel_randTangentNormVector(Rnext);
            //     u_start_second_iter.R = stiefel_normalize(Rnext, u_start_second_iter.R);
            //     u_start_second_iter.T = rand(size(Tnext));
            //     u_start_second_iter.T = stiefel_normalize_han(u_start.T);
            //     [lambda_pim_after_shift, v_pim_after_shift] = pim_function_genproc( ...
            //         rhess_shifted_fun_han, u_start_second_iter, stiefel_normalize_han, thresh);
            SomUtils::VecMatD RnextTgShift(sz_.n_, SomUtils::MatD::Zero(staircaseNextStepLevel, sz_.d_));
            stiefelRandTgNormVector(Rnext, RnextTgShift);
            SomUtils::VecMatD RnextTgNormShift(sz_.n_, SomUtils::MatD::Zero(staircaseNextStepLevel, sz_.d_));
            SomUtils::normalizeEucl(RnextTgShift, RnextTgNormShift);

            auto TnextTgShift = SomUtils::MatD::Random(staircaseNextStepLevel, sz_.n_);
            SomUtils::MatD TnextTgNormShift(SomUtils::MatD::Zero(staircaseNextStepLevel, sz_.n_));
            SomUtils::normalizeEucl(TnextTgShift, TnextTgNormShift);

            auto LambdasNextTgShift = SomUtils::MatD::Random(numEdges_, 1);
            SomUtils::MatD LambdasNextTgNormShift(SomUtils::MatD::Zero(numEdges_, 1));
            SomUtils::normalizeEucl(LambdasNextTgShift, LambdasNextTgNormShift);

            double lambdaPimShift = 1e+6; // "after" shift is intended
            lsomPimFunctionGenprocShifted(Rnext, Tnext, LambdasNext,
                                          RnextTgNorm, TnextTgNorm, LambdasNextTgNormShift,
                                          mu, lambdaPimShift,
                                          vPimRshift, vPimTshift, vPimLambdasShift);

            //     disp(['Difference between lambda_pim_after_shift*v_pim_after_shift ' ...
            //         'and H_SH(v_pim_after_shift) should be in the order of the tolerance:'])
            //     eigencheck_hessian_genproc(lambda_pim_after_shift, v_pim_after_shift, ...
            //         rhess_shifted_fun_han);
            std::cout << "Difference between lambda_pim_after_shift*v_pim_after_shift"
                      << "and H_SH(v_pim_after_shift) should be in the order of the tolerance:" << std::endl;
            eigencheckHessianGenprocShifted(lambdaPimShift,
                                            Rnext, vPimRshift, Tnext, vPimTshift, LambdasNext, vPimLambdasShift,
                                            mu);
            highestNormEigenval = lambdaPimShift + mu;
            std::cout << "Difference between (lambda_pim_after_shift + mu)*v_pim_after_shift"
                      << "and H_SH(v_pim_after_shift) should be in the order of the tolerance:" << std::endl;
            eigencheckHessianGenproc(highestNormEigenval,
                                     Rnext, vPimRshift, Tnext, vPimTshift, LambdasNext, vPimLambdasShift,
                                     mu);
            // ROFL_VAR3(highestNormEigenval, vPimRshift[0], vPimTshift);
            // vPimR = vPimRshift;
            // vPimT = vPimTshift;
        }
        else
        {
            highestNormEigenval = lambdaPim;
            vPimRshift = vPimR;
            vPimTshift = vPimT;
            vPimLambdasShift = vPimLambdas;
        }

        if (highestNormEigenval > 0)
        {
            lambdaPimOut = highestNormEigenval;
            vPimRout = vPimRshift;
            vPimTout = vPimTshift;
            vPimLambdasOut = vPimLambdasShift;
            ROFL_VAR2(highestNormEigenval, "hne > 0 -> avoiding linesearch")
            return;
        }

        //////!!!!/////!!!!
        // // %Preparing linesearch
        // nrs_next = problem_struct_next.sz(1);
        // d = problem_struct_next.sz(2);
        // N = problem_struct_next.sz(3);
        SomUtils::SomSize szNext(staircaseNextStepLevel, sz_.d_, sz_.n_);

        int e = numEdges_;

        integer numoftypes = 3;         // 2 i.e. (3D) Stiefel + Euclidean
        integer numofmani1 = szNext.n_; // num of Stiefel manifolds
        integer numofmani2 = 1;
        integer numofmani3 = 1;

        ROPTLIB::Stiefel mani1(staircaseNextStepLevel, sz_.d_);
        mani1.ChooseParamsSet2();
        ROPTLIB::Euclidean mani2(staircaseNextStepLevel, sz_.n_);
        ROPTLIB::Euclidean mani3(e);
        ROPTLIB::ProductManifold ProdManiNextLsom(numoftypes,
                                                  &mani1, numofmani1, &mani2, numofmani2, &mani3, numofmani3);

        Vector xIn = ProdManiNextLsom.RandominManifold(); //!! in other cases xIn would have been a pointer

        // tuple_next.R = stiefelfactory(nrs_next, d, N);
        // tuple_next.T = euclideanfactory(nrs_next, N);
        // M = productmanifold(tuple_next);
        // step2.M = M;
        // step2.sz = [nrs_next, d, N];
        // step2.cost = @(x) cost_genproc(x, problem_struct_next);
        // step2.grad = @(x) grad_genproc(x, problem_struct_next);
        // step2.hess = @(x, u) hess_genproc(x, u, problem_struct_next);

        // // % alpha = min(lambdas_moved) + lambdas_max;
        // // % alpha_linesearch = 10; // %TODO: set this correctly
        // // % SDPLRval = 10; // %TODO: set this correctly

        // disp("Now performing linesearch...");
        // // %Note: first output param of linesearch() would be "stepsize"
        // [~, Y0] = linesearch_decrease(step2, ...
        //     Xnext, v_pim_after_shift, cost_genproc(Xnext,problem_struct_next));

        // lambda_pim_out = highest_norm_eigenval;
        // v_pim_out = v_pim_after_shift;

        if (armijo)
        {
            { // EigToRopt scope for xIn

                int rotSz = szNext.p_ * szNext.d_;
                // int translSz = szNext.p_;

                int gElemIdx = 0;
                // fill result with computed gradient values: R
                for (int i = 0; i < sz_.n_; ++i)
                {
                    // ROFL_VAR1(gElemIdx);
                    // ROFL_VAR2("\n", rgR[gElemIdx]);
                    // result->GetElement(gElemIdx).SetToIdentity(); // Ri
                    // result->GetElement(gElemIdx).Print("Ri before assignment");

                    Vector RnextROPT(staircaseNextStepLevel, sz_.d_);
                    // RnextROPT.Initialize();
                    realdp *GroptlibWriteArray = RnextROPT.ObtainWriteEntireData();
                    for (int j = 0; j < rotSz; ++j)
                    {
                        // ROFL_VAR2(i, j);
                        // RnextROPT.Print("RnextROPT before assignment");

                        // ROFL_VAR1(RnextROPT.GetElement(j, 0));

                        GroptlibWriteArray[j] = Rnext[i].reshaped(sz_.d_ * staircaseNextStepLevel, 1)(j);

                        // ROFL_VAR1("");
                        // RnextROPT.Print("RnextROPT after assignment");
                    }
                    RnextROPT.CopyTo(xIn.GetElement(gElemIdx));
                    // result->GetElement(gElemIdx).Print("Riem. grad Ri after assignment");
                    gElemIdx++;
                }

                // fill result with computed gradient values: T

                Vector TnextROPT(staircaseNextStepLevel, sz_.n_);
                realdp *GroptlibWriteArray = TnextROPT.ObtainWriteEntireData();
                for (int j = 0; j < staircaseNextStepLevel * sz_.n_; ++j)
                {
                    // TnextROPT.Print("TnextROPT before assignment");

                    // ROFL_VAR1(RnextROPT.GetElement(j, 0));

                    GroptlibWriteArray[j] = Tnext.reshaped(sz_.n_ * staircaseNextStepLevel, 1)(j);

                    // ROFL_VAR1("");
                    // TnextROPT.Print("TnextROPT after assignment");
                }
                TnextROPT.CopyTo(xIn.GetElement(gElemIdx));

                gElemIdx++;

                // fill result with computed gradient values: Lambdas
                Vector LambdasNextROPT(numEdges_);
                realdp *GroptlibWriteArray2 = LambdasNextROPT.ObtainWriteEntireData();
                for (int j = 0; j < numEdges_; ++j)
                {
                    // TnextROPT.Print("TnextROPT before assignment");

                    // ROFL_VAR1(RnextROPT.GetElement(j, 0));

                    GroptlibWriteArray2[j] = LambdasNext.reshaped(numEdges_, 1)(j);

                    // ROFL_VAR1("");
                    // TnextROPT.Print("TnextROPT after assignment");
                }
                LambdasNextROPT.CopyTo(xIn.GetElement(gElemIdx));
            } // end of EigToRopt scope for xIn

            linesearchArmijoROPTLIB(xIn, szNext, Y0);
        }
        else
        {
            SomUtils::VecMatD Y0R(sz_.n_, SomUtils::MatD::Zero(staircaseNextStepLevel, sz_.d_));
            SomUtils::MatD Y0T(SomUtils::MatD::Zero(staircaseNextStepLevel, sz_.n_));
            SomUtils::MatD Y0Lambdas(SomUtils::MatD::Zero(numEdges_, 1));
            linesearchDummyLsom(costCurr_, Rnext, Tnext, LambdasNext,
                                vPimRshift, vPimTshift, vPimLambdasShift, Y0R, Y0T, Y0Lambdas);

#ifdef SOM_DEBUG_DUMP // debug CSV dumps into the working directory (off by default)
            // ls Dummy debug: save on file scope
            {
                { // costCurr
                    std::ofstream outfile;

                    outfile.open("costCurr.csv", std::ios_base::trunc);
                    outfile << costCurr_;
                    outfile.close();
                }

                { // Rnext
                    std::ofstream outfile;

                    outfile.open("Rnext.csv", std::ios_base::trunc);
                    if (!outfile.is_open())
                    {
                        ROFL_VAR1("Error opening outfile")
                        ROFL_ASSERT(0);
                    }
                    for (int i = 0; i < sz_.n_; ++i)
                        outfile << Rnext[i].reshaped<Eigen::ColMajor>(Rnext[i].rows() * Rnext[i].cols(), 1) << std::endl;
                    outfile.close();
                }

                { // Tnext
                    std::ofstream outfile;

                    outfile.open("Tnext.csv", std::ios_base::trunc);
                    if (!outfile.is_open())
                    {
                        ROFL_VAR1("Error opening outfile")
                        ROFL_ASSERT(0);
                    }
                    outfile << Tnext.reshaped<Eigen::ColMajor>(Tnext.rows() * Tnext.cols(), 1);
                    outfile.close();
                }

                { // vPimRshift
                    std::ofstream outfile;

                    outfile.open("vPimRshift.csv", std::ios_base::trunc);
                    if (!outfile.is_open())
                    {
                        ROFL_VAR1("Error opening outfile")
                        ROFL_ASSERT(0);
                    }
                    for (int i = 0; i < sz_.n_; ++i)
                        outfile << vPimRshift[i].reshaped<Eigen::ColMajor>(vPimRshift[i].rows() * vPimRshift[i].cols(), 1) << std::endl;
                    outfile.close();
                }

                { // vPimTshift
                    std::ofstream outfile;

                    outfile.open("vPimTshift.csv", std::ios_base::trunc);
                    if (!outfile.is_open())
                    {
                        ROFL_VAR1("Error opening outfile")
                        ROFL_ASSERT(0);
                    }
                    outfile << vPimTshift.reshaped<Eigen::ColMajor>(vPimTshift.rows() * vPimTshift.cols(), 1);
                    outfile.close();
                }

                { // Y0R
                    std::ofstream outfile;

                    outfile.open("Y0R.csv", std::ios_base::trunc);
                    if (!outfile.is_open())
                    {
                        ROFL_VAR1("Error opening outfile")
                        ROFL_ASSERT(0);
                    }
                    for (int i = 0; i < sz_.n_; ++i)
                        outfile << Y0R[i].reshaped<Eigen::ColMajor>(Y0R[i].rows() * Y0R[i].cols(), 1) << std::endl;
                    outfile.close();
                }

                { // Y0T
                    std::ofstream outfile;

                    outfile.open("Y0T.csv", std::ios_base::trunc);
                    if (!outfile.is_open())
                    {
                        ROFL_VAR1("Error opening outfile")
                        ROFL_ASSERT(0);
                    }
                    outfile << Y0T.reshaped<Eigen::ColMajor>(Y0T.rows() * Y0T.cols(), 1);
                    outfile.close();
                }
            }
#endif

            Y0 = ProdManiNextLsom.RandominManifold();
            // ROFL_VAR1(Y0T);

            { // EigToRopt scope for Y0

                int rotSz = szNext.p_ * szNext.d_;
                // int translSz = szNext.p_;

                int gElemIdx = 0;
                // fill result with computed gradient values: R
                for (int i = 0; i < sz_.n_; ++i)
                {
                    // ROFL_VAR1(gElemIdx);
                    // ROFL_VAR2("\n", rgR[gElemIdx]);
                    // result->GetElement(gElemIdx).SetToIdentity(); // Ri
                    // result->GetElement(gElemIdx).Print("Ri before assignment");

                    Vector RnextROPT(staircaseNextStepLevel, sz_.d_);
                    // RnextROPT.Initialize();
                    realdp *GroptlibWriteArray = RnextROPT.ObtainWriteEntireData();
                    for (int j = 0; j < rotSz; ++j)
                    {
                        // ROFL_VAR2(i, j);
                        // RnextROPT.Print("RnextROPT before assignment");

                        // ROFL_VAR1(RnextROPT.GetElement(j, 0));

                        GroptlibWriteArray[j] = Y0R[i].reshaped(sz_.d_ * staircaseNextStepLevel, 1)(j);

                        // ROFL_VAR1("");
                        // RnextROPT.Print("RnextROPT after assignment");
                    }
                    RnextROPT.CopyTo(Y0.GetElement(gElemIdx));
                    // result->GetElement(gElemIdx).Print("Riem. grad Ri after assignment");
                    gElemIdx++;
                }

                // fill result with computed gradient values: T

                Vector TnextROPT(staircaseNextStepLevel, sz_.n_);
                realdp *GroptlibWriteArray = TnextROPT.ObtainWriteEntireData();
                for (int j = 0; j < staircaseNextStepLevel * sz_.n_; ++j)
                {
                    // TnextROPT.Print("TnextROPT before assignment");

                    // ROFL_VAR1(RnextROPT.GetElement(j, 0));

                    GroptlibWriteArray[j] = Y0T.reshaped(sz_.n_ * staircaseNextStepLevel, 1)(j);

                    // ROFL_VAR1("");
                    // TnextROPT.Print("TnextROPT after assignment");
                }
                // TnextROPT.Print("line 1215");
                // Y0.GetElement(gElemIdx).Print("line 1216");
                TnextROPT.CopyTo(Y0.GetElement(gElemIdx));

                gElemIdx++;

                // fill result with computed gradient values: Lambdas
                Vector LambdasNextROPT(numEdges_);
                realdp *GroptlibWriteArray2 = LambdasNextROPT.ObtainWriteEntireData();
                for (int j = 0; j < numEdges_; ++j)
                {
                    // TnextROPT.Print("TnextROPT before assignment");

                    // ROFL_VAR1(RnextROPT.GetElement(j, 0));

                    GroptlibWriteArray2[j] = LambdasNext.reshaped(numEdges_, 1)(j);

                    // ROFL_VAR1("");
                    // TnextROPT.Print("TnextROPT after assignment");
                }
                LambdasNextROPT.CopyTo(Y0.GetElement(gElemIdx));
            } // end of EigToRopt scope for xIn
        }

        lambdaPimOut = highestNormEigenval;
        vPimRout = vPimRshift;
        vPimTout = vPimTshift;
    }

    void LsomProblem::lsomPimHessianGenprocEigenWithStartingPts(double thresh,
                                                                const SomUtils::VecMatD &R, const SomUtils::MatD &T, const SomUtils::MatD &Lambdas,
                                                                const SomUtils::VecMatD &RnextTgNormStart, const SomUtils::MatD &TnextTgNormStart, const SomUtils::MatD &LambdasNextTgNormStart,
                                                                const SomUtils::VecMatD &Rnext2ndTgNormStart, const SomUtils::MatD &Tnext2ndTgNormStart, const SomUtils::MatD &LambdasNext2ndTgNormStart,
                                                                Vector &Y0, double &lambdaPimOut,
                                                                SomUtils::VecMatD &vPimRout, SomUtils::MatD &vPimTout, SomUtils::MatD &vPimLambdasOut,
                                                                bool armijo) const
    {
        // [Y_star, lambda, v] = rsom_pim_hessian_genproc( ...
        //     X, problem_struct_next, thr);
        // disp("v") // %just to remove unused variable warning
        // disp(v)
        // if lambda > 0
        //     disp("R, T eigenvals > 0: exiting staircase")
        // break;

        /////////////////////////////////////////////////////
        // if ~exist('thresh', 'var')
        //     thresh = 1e-6;
        // end

        // Rnext = cat_zero_rows_3d_array(X.R);
        // Tnext = cat_zero_row(X.T);
        // Xnext.R = Rnext;
        // Xnext.T = Tnext;
        // rhess_fun_han = @(u) hess_genproc(Xnext,u,problem_struct_next);
        int staircaseNextStepLevel = T.rows() + 1; // T rows get increased hereafter
        ROFL_VAR1(staircaseNextStepLevel);
        SomUtils::VecMatD Rnext(sz_.n_, SomUtils::MatD::Zero(staircaseNextStepLevel, sz_.d_));
        SomUtils::catZeroRow3dArray(R, Rnext);
        SomUtils::MatD Tnext(SomUtils::MatD::Zero(staircaseNextStepLevel, sz_.n_));
        SomUtils::catZeroRow(T, Tnext);

        SomUtils::MatD LambdasNext(SomUtils::MatD::Zero(numEdges_, 1));
        LambdasNext = Lambdas;

        // stiefel_normalize_han = @(x) x./ (norm(x(:))); //Note: this is basically eucl_normalize_han

        // u_start.R = stiefel_randTangentNormVector(Rnext);
        // SomUtils::VecMatD RnextTg(sz_.n_, SomUtils::MatD::Zero(staircaseNextStepLevel, sz_.d_));
        // stiefelRandTgNormVector(Rnext, RnextTg);
        // // u_start.R = stiefel_normalize(Rnext, u_start.R);
        // SomUtils::VecMatD RnextTgNorm(sz_.n_, SomUtils::MatD::Zero(staircaseNextStepLevel, sz_.d_));
        // SomUtils::normalizeEucl(RnextTg, RnextTgNorm);

        // // u_start.T = rand(size(Tnext));
        // auto TnextTg = SomUtils::MatD::Random(staircaseNextStepLevel, sz_.n_);
        // // u_start.T = stiefel_normalize_han(u_start.T);
        // SomUtils::MatD TnextTgNorm(SomUtils::MatD::Zero(staircaseNextStepLevel, sz_.n_));
        // SomUtils::normalizeEucl(TnextTg, TnextTgNorm);

        // auto LambdasNextTg = SomUtils::MatD::Random(numEdges_, 1);
        // // u_start.T = stiefel_normalize_han(u_start.T);
        // SomUtils::MatD LambdasNextTgNorm(SomUtils::MatD::Zero(numEdges_, 1));
        // SomUtils::normalizeEucl(LambdasNextTg, LambdasNextTgNorm);

        // [lambda_pim, v_pim] = pim_function_genproc(rhess_fun_han, u_start, stiefel_normalize_han, thresh);
        // disp('Difference between lambda*v_max and H(v_max) should be in the order of the tolerance:')
        double lambdaPim = 1e+6;
        SomUtils::VecMatD vPimR(sz_.n_, SomUtils::MatD::Zero(staircaseNextStepLevel, sz_.d_));
        SomUtils::MatD vPimT(SomUtils::MatD::Zero(staircaseNextStepLevel, sz_.n_));
        SomUtils::MatD vPimLambdas(SomUtils::MatD::Zero(numEdges_, 1));

        lsomPimFunctionGenproc(Rnext, Tnext, LambdasNext,
                               Rnext2ndTgNormStart, Tnext2ndTgNormStart, LambdasNext2ndTgNormStart,
                               lambdaPim, vPimR, vPimT, vPimLambdas);
        std::cout << "Difference between lambda_pim_after_shift*v_pim_after_shift"
                  << " and H_SH(v_pim_after_shift) should be in the order of the tolerance:" << std::endl;
        eigencheckHessianGenproc(lambdaPim, Rnext, vPimR, Tnext, vPimT, LambdasNext, vPimLambdas);

        // if lambda_pim>0
        double highestNormEigenval = 1e+6;
        SomUtils::VecMatD vPimRshift(sz_.n_, SomUtils::MatD::Zero(staircaseNextStepLevel, sz_.d_));
        SomUtils::MatD vPimTshift(SomUtils::MatD::Zero(staircaseNextStepLevel, sz_.n_));
        SomUtils::MatD vPimLambdasShift(SomUtils::MatD::Zero(numEdges_, 1));
        if (lambdaPim > 0)
        {
            std::cout << "lambdaPim " << lambdaPim << std::endl;
            double mu = 1.1 * lambdaPim;

            //     rhess_shifted_fun_han = @(u) hess_genproc_shifted(Xnext,u,mu,problem_struct_next);

            //     // %run shifted power iteration
            //     u_start_second_iter.R = stiefel_randTangentNormVector(Rnext);
            //     u_start_second_iter.R = stiefel_normalize(Rnext, u_start_second_iter.R);
            //     u_start_second_iter.T = rand(size(Tnext));
            //     u_start_second_iter.T = stiefel_normalize_han(u_start.T);
            //     [lambda_pim_after_shift, v_pim_after_shift] = pim_function_genproc( ...
            //         rhess_shifted_fun_han, u_start_second_iter, stiefel_normalize_han, thresh);
            // SomUtils::VecMatD RnextTgShift(sz_.n_, SomUtils::MatD::Zero(staircaseNextStepLevel, sz_.d_));
            // stiefelRandTgNormVector(Rnext, RnextTgShift);
            // SomUtils::VecMatD RnextTgNormShift(sz_.n_, SomUtils::MatD::Zero(staircaseNextStepLevel, sz_.d_));
            // SomUtils::normalizeEucl(RnextTgShift, RnextTgNormShift);

            // auto TnextTgShift = SomUtils::MatD::Random(staircaseNextStepLevel, sz_.n_);
            // SomUtils::MatD TnextTgNormShift(SomUtils::MatD::Zero(staircaseNextStepLevel, sz_.n_));
            // SomUtils::normalizeEucl(TnextTgShift, TnextTgNormShift);

            // auto LambdasNextTgShift = SomUtils::MatD::Random(numEdges_, 1);
            // SomUtils::MatD LambdasNextTgNormShift(SomUtils::MatD::Zero(numEdges_, 1));
            // SomUtils::normalizeEucl(LambdasNextTgShift, LambdasNextTgNormShift);

            double lambdaPimShift = 1e+6; // "after" shift is intended
            lsomPimFunctionGenprocShifted(Rnext, Tnext, LambdasNext,
                                          Rnext2ndTgNormStart, Tnext2ndTgNormStart, LambdasNext2ndTgNormStart,
                                          mu, lambdaPimShift,
                                          vPimRshift, vPimTshift, vPimLambdasShift);

            //     disp(['Difference between lambda_pim_after_shift*v_pim_after_shift ' ...
            //         'and H_SH(v_pim_after_shift) should be in the order of the tolerance:'])
            //     eigencheck_hessian_genproc(lambda_pim_after_shift, v_pim_after_shift, ...
            //         rhess_shifted_fun_han);
            std::cout << "Difference between lambda_pim_after_shift*v_pim_after_shift"
                      << "and H_SH(v_pim_after_shift) should be in the order of the tolerance:" << std::endl;
            eigencheckHessianGenprocShifted(lambdaPimShift,
                                            Rnext, vPimRshift, Tnext, vPimTshift, LambdasNext, vPimLambdasShift,
                                            mu);
            highestNormEigenval = lambdaPimShift + mu;
            std::cout << "Difference between (lambda_pim_after_shift + mu)*v_pim_after_shift"
                      << "and H_SH(v_pim_after_shift) should be in the order of the tolerance:" << std::endl;
            eigencheckHessianGenproc(highestNormEigenval,
                                     Rnext, vPimRshift, Tnext, vPimTshift, LambdasNext, vPimLambdasShift,
                                     mu);
            // ROFL_VAR3(highestNormEigenval, vPimRshift[0], vPimTshift);
            // vPimR = vPimRshift;
            // vPimT = vPimTshift;
        }
        else
        {
            highestNormEigenval = lambdaPim;
            vPimRshift = vPimR;
            vPimTshift = vPimT;
            vPimLambdasShift = vPimLambdas;
        } // SMALL VERSION UP TO HERE!!

        if (highestNormEigenval > 0)
        {
            lambdaPimOut = highestNormEigenval;
            vPimRout = vPimRshift;
            vPimTout = vPimTshift;
            vPimLambdasOut = vPimLambdasShift;
            ROFL_VAR2(highestNormEigenval, "hne > 0 -> avoiding linesearch")
            return;
        }

        //////!!!!/////!!!!
        // // %Preparing linesearch
        // nrs_next = problem_struct_next.sz(1);
        // d = problem_struct_next.sz(2);
        // N = problem_struct_next.sz(3);
        SomUtils::SomSize szNext(staircaseNextStepLevel, sz_.d_, sz_.n_);

        int e = numEdges_;

        integer numoftypes = 3;         // 2 i.e. (3D) Stiefel + Euclidean
        integer numofmani1 = szNext.n_; // num of Stiefel manifolds
        integer numofmani2 = 1;
        integer numofmani3 = 1;

        ROPTLIB::Stiefel mani1(staircaseNextStepLevel, sz_.d_);
        mani1.ChooseParamsSet2();
        ROPTLIB::Euclidean mani2(staircaseNextStepLevel, sz_.n_);
        ROPTLIB::Euclidean mani3(e);
        ROPTLIB::ProductManifold ProdManiNextLsom(numoftypes,
                                                  &mani1, numofmani1, &mani2, numofmani2, &mani3, numofmani3);

        Vector xIn = ProdManiNextLsom.RandominManifold(); //!! in other cases xIn would have been a pointer

        // tuple_next.R = stiefelfactory(nrs_next, d, N);
        // tuple_next.T = euclideanfactory(nrs_next, N);
        // M = productmanifold(tuple_next);
        // step2.M = M;
        // step2.sz = [nrs_next, d, N];
        // step2.cost = @(x) cost_genproc(x, problem_struct_next);
        // step2.grad = @(x) grad_genproc(x, problem_struct_next);
        // step2.hess = @(x, u) hess_genproc(x, u, problem_struct_next);

        // // % alpha = min(lambdas_moved) + lambdas_max;
        // // % alpha_linesearch = 10; // %TODO: set this correctly
        // // % SDPLRval = 10; // %TODO: set this correctly

        // disp("Now performing linesearch...");
        // // %Note: first output param of linesearch() would be "stepsize"
        // [~, Y0] = linesearch_decrease(step2, ...
        //     Xnext, v_pim_after_shift, cost_genproc(Xnext,problem_struct_next));

        // lambda_pim_out = highest_norm_eigenval;
        // v_pim_out = v_pim_after_shift;

        if (armijo)
        {
            { // EigToRopt scope for xIn

                int rotSz = szNext.p_ * szNext.d_;
                // int translSz = szNext.p_;

                int gElemIdx = 0;
                // fill result with computed gradient values: R
                for (int i = 0; i < sz_.n_; ++i)
                {
                    // ROFL_VAR1(gElemIdx);
                    // ROFL_VAR2("\n", rgR[gElemIdx]);
                    // result->GetElement(gElemIdx).SetToIdentity(); // Ri
                    // result->GetElement(gElemIdx).Print("Ri before assignment");

                    Vector RnextROPT(staircaseNextStepLevel, sz_.d_);
                    // RnextROPT.Initialize();
                    realdp *GroptlibWriteArray = RnextROPT.ObtainWriteEntireData();
                    for (int j = 0; j < rotSz; ++j)
                    {
                        // ROFL_VAR2(i, j);
                        // RnextROPT.Print("RnextROPT before assignment");

                        // ROFL_VAR1(RnextROPT.GetElement(j, 0));

                        GroptlibWriteArray[j] = Rnext[i].reshaped(sz_.d_ * staircaseNextStepLevel, 1)(j);

                        // ROFL_VAR1("");
                        // RnextROPT.Print("RnextROPT after assignment");
                    }
                    RnextROPT.CopyTo(xIn.GetElement(gElemIdx));
                    // result->GetElement(gElemIdx).Print("Riem. grad Ri after assignment");
                    gElemIdx++;
                }

                // fill result with computed gradient values: T

                Vector TnextROPT(staircaseNextStepLevel, sz_.n_);
                realdp *GroptlibWriteArray = TnextROPT.ObtainWriteEntireData();
                for (int j = 0; j < staircaseNextStepLevel * sz_.n_; ++j)
                {
                    // TnextROPT.Print("TnextROPT before assignment");

                    // ROFL_VAR1(RnextROPT.GetElement(j, 0));

                    GroptlibWriteArray[j] = Tnext.reshaped(sz_.n_ * staircaseNextStepLevel, 1)(j);

                    // ROFL_VAR1("");
                    // TnextROPT.Print("TnextROPT after assignment");
                }
                TnextROPT.CopyTo(xIn.GetElement(gElemIdx));

                gElemIdx++;

                // fill result with computed gradient values: Lambdas
                Vector LambdasNextROPT(numEdges_);
                realdp *GroptlibWriteArray2 = LambdasNextROPT.ObtainWriteEntireData();
                for (int j = 0; j < numEdges_; ++j)
                {
                    // TnextROPT.Print("TnextROPT before assignment");

                    // ROFL_VAR1(RnextROPT.GetElement(j, 0));

                    GroptlibWriteArray2[j] = LambdasNext.reshaped(numEdges_, 1)(j);

                    // ROFL_VAR1("");
                    // TnextROPT.Print("TnextROPT after assignment");
                }
                LambdasNextROPT.CopyTo(xIn.GetElement(gElemIdx));
            } // end of EigToRopt scope for xIn

            linesearchArmijoROPTLIB(xIn, szNext, Y0);
        }
        else
        {
            SomUtils::VecMatD Y0R(sz_.n_, SomUtils::MatD::Zero(staircaseNextStepLevel, sz_.d_));
            SomUtils::MatD Y0T(SomUtils::MatD::Zero(staircaseNextStepLevel, sz_.n_));
            SomUtils::MatD Y0Lambdas(SomUtils::MatD::Zero(numEdges_, 1));
            linesearchDummyLsom(costCurr_, Rnext, Tnext, LambdasNext,
                                vPimRshift, vPimTshift, vPimLambdasShift, Y0R, Y0T, Y0Lambdas);

#ifdef SOM_DEBUG_DUMP // debug CSV dumps into the working directory (off by default)
            // ls Dummy debug: save on file scope
            {
                { // costCurr
                    std::ofstream outfile;

                    outfile.open("costCurr.csv", std::ios_base::trunc);
                    outfile << costCurr_;
                    outfile.close();
                }

                { // Rnext
                    std::ofstream outfile;

                    outfile.open("Rnext.csv", std::ios_base::trunc);
                    if (!outfile.is_open())
                    {
                        ROFL_VAR1("Error opening outfile")
                        ROFL_ASSERT(0);
                    }
                    for (int i = 0; i < sz_.n_; ++i)
                        outfile << Rnext[i].reshaped<Eigen::ColMajor>(Rnext[i].rows() * Rnext[i].cols(), 1) << std::endl;
                    outfile.close();
                }

                { // Tnext
                    std::ofstream outfile;

                    outfile.open("Tnext.csv", std::ios_base::trunc);
                    if (!outfile.is_open())
                    {
                        ROFL_VAR1("Error opening outfile")
                        ROFL_ASSERT(0);
                    }
                    outfile << Tnext.reshaped<Eigen::ColMajor>(Tnext.rows() * Tnext.cols(), 1);
                    outfile.close();
                }

                { // vPimRshift
                    std::ofstream outfile;

                    outfile.open("vPimRshift.csv", std::ios_base::trunc);
                    if (!outfile.is_open())
                    {
                        ROFL_VAR1("Error opening outfile")
                        ROFL_ASSERT(0);
                    }
                    for (int i = 0; i < sz_.n_; ++i)
                        outfile << vPimRshift[i].reshaped<Eigen::ColMajor>(vPimRshift[i].rows() * vPimRshift[i].cols(), 1) << std::endl;
                    outfile.close();
                }

                { // vPimTshift
                    std::ofstream outfile;

                    outfile.open("vPimTshift.csv", std::ios_base::trunc);
                    if (!outfile.is_open())
                    {
                        ROFL_VAR1("Error opening outfile")
                        ROFL_ASSERT(0);
                    }
                    outfile << vPimTshift.reshaped<Eigen::ColMajor>(vPimTshift.rows() * vPimTshift.cols(), 1);
                    outfile.close();
                }

                { // Y0R
                    std::ofstream outfile;

                    outfile.open("Y0R.csv", std::ios_base::trunc);
                    if (!outfile.is_open())
                    {
                        ROFL_VAR1("Error opening outfile")
                        ROFL_ASSERT(0);
                    }
                    for (int i = 0; i < sz_.n_; ++i)
                        outfile << Y0R[i].reshaped<Eigen::ColMajor>(Y0R[i].rows() * Y0R[i].cols(), 1) << std::endl;
                    outfile.close();
                }

                { // Y0T
                    std::ofstream outfile;

                    outfile.open("Y0T.csv", std::ios_base::trunc);
                    if (!outfile.is_open())
                    {
                        ROFL_VAR1("Error opening outfile")
                        ROFL_ASSERT(0);
                    }
                    outfile << Y0T.reshaped<Eigen::ColMajor>(Y0T.rows() * Y0T.cols(), 1);
                    outfile.close();
                }
            }
#endif

            Y0 = ProdManiNextLsom.RandominManifold();
            // ROFL_VAR1(Y0T);

            { // EigToRopt scope for Y0

                int rotSz = szNext.p_ * szNext.d_;
                // int translSz = szNext.p_;

                int gElemIdx = 0;
                // fill result with computed gradient values: R
                for (int i = 0; i < sz_.n_; ++i)
                {
                    // ROFL_VAR1(gElemIdx);
                    // ROFL_VAR2("\n", rgR[gElemIdx]);
                    // result->GetElement(gElemIdx).SetToIdentity(); // Ri
                    // result->GetElement(gElemIdx).Print("Ri before assignment");

                    Vector RnextROPT(staircaseNextStepLevel, sz_.d_);
                    // RnextROPT.Initialize();
                    realdp *GroptlibWriteArray = RnextROPT.ObtainWriteEntireData();
                    for (int j = 0; j < rotSz; ++j)
                    {
                        // ROFL_VAR2(i, j);
                        // RnextROPT.Print("RnextROPT before assignment");

                        // ROFL_VAR1(RnextROPT.GetElement(j, 0));

                        GroptlibWriteArray[j] = Y0R[i].reshaped(sz_.d_ * staircaseNextStepLevel, 1)(j);

                        // ROFL_VAR1("");
                        // RnextROPT.Print("RnextROPT after assignment");
                    }
                    RnextROPT.CopyTo(Y0.GetElement(gElemIdx));
                    // result->GetElement(gElemIdx).Print("Riem. grad Ri after assignment");
                    gElemIdx++;
                }

                // fill result with computed gradient values: T

                Vector TnextROPT(staircaseNextStepLevel, sz_.n_);
                realdp *GroptlibWriteArray = TnextROPT.ObtainWriteEntireData();
                for (int j = 0; j < staircaseNextStepLevel * sz_.n_; ++j)
                {
                    // TnextROPT.Print("TnextROPT before assignment");

                    // ROFL_VAR1(RnextROPT.GetElement(j, 0));

                    GroptlibWriteArray[j] = Y0T.reshaped(sz_.n_ * staircaseNextStepLevel, 1)(j);

                    // ROFL_VAR1("");
                    // TnextROPT.Print("TnextROPT after assignment");
                }
                // TnextROPT.Print("line 1215");
                // Y0.GetElement(gElemIdx).Print("line 1216");
                TnextROPT.CopyTo(Y0.GetElement(gElemIdx));

                gElemIdx++;

                // fill result with computed gradient values: Lambdas
                Vector LambdasNextROPT(numEdges_);
                realdp *GroptlibWriteArray2 = LambdasNextROPT.ObtainWriteEntireData();
                for (int j = 0; j < numEdges_; ++j)
                {
                    // TnextROPT.Print("TnextROPT before assignment");

                    // ROFL_VAR1(RnextROPT.GetElement(j, 0));

                    GroptlibWriteArray2[j] = LambdasNext.reshaped(numEdges_, 1)(j);

                    // ROFL_VAR1("");
                    // TnextROPT.Print("TnextROPT after assignment");
                }
                LambdasNextROPT.CopyTo(Y0.GetElement(gElemIdx));
            } // end of EigToRopt scope for xIn
        }

        lambdaPimOut = highestNormEigenval;
        vPimRout = vPimRshift;
        vPimTout = vPimTshift;
    }

    void LsomProblem::lsomEscapeHessianGenprocEigen(const SomUtils::VecMatD &R, const SomUtils::MatD &T, const SomUtils::MatD &Lambdas,
                                                    Vector &Y0, double &lambdaOut,
                                                    SomUtils::VecMatD &vRout, SomUtils::MatD &vTout, SomUtils::MatD &vLambdasOut) const
    {
        int staircaseStepLevel = T.rows() + 1; // TODO: this has likely to be passed as param
        ROFL_VAR1(staircaseStepLevel);
        SomUtils::VecMatD Rnext(sz_.n_, SomUtils::MatD::Zero(staircaseStepLevel, sz_.d_));
        SomUtils::catZeroRow3dArray(R, Rnext);
        SomUtils::MatD Tnext(SomUtils::MatD::Zero(staircaseStepLevel, sz_.n_));
        SomUtils::catZeroRow(T, Tnext);
        SomUtils::MatD LambdasNext = Lambdas;

        /**
         * makeHmat()
         */

        // Xvec = vectorizeXrt(X);
        // vecsz = length(Xvec);
        // Hmat = zeros(vecsz);
        SomUtils::MatD Xvec(staircaseStepLevel * sz_.d_ * sz_.n_ + staircaseStepLevel * sz_.n_ + numEdges_, 1);
        vectorizeRTLambdas(Rnext, Tnext, LambdasNext, Xvec);

        int vecsz = Xvec.rows();
        SomUtils::MatD Hmat(SomUtils::MatD::Zero(vecsz, vecsz));

        SomUtils::SomSize somSzNext(staircaseStepLevel, sz_.d_, sz_.n_);

        ROPTLIB::LsomProblem ProbNext(somSzNext, tijs_, edges_);

        ProbNext.makeHmatLsom(Xvec, somSzNext, Hmat);
        ROFL_VAR1(Hmat)

        if (!SomUtils::isEqualFloats(Hmat - Hmat.transpose(), SomUtils::MatD::Zero(vecsz, vecsz)))
        {
            // Checking whether anti-symmetric part is zero
            ROFL_ERR("Hessian NOT symmetric")
            ROFL_ERR((Hmat - Hmat.transpose()).cwiseAbs().maxCoeff())
            // ROFL_ASSERT(0)
        }

        // Eigen::SelfAdjointEigenSolver<SomUtils::MatD> es;
        // es.compute(Hmat);
        // auto eigvals = es.eigenvalues(); // TODO: check how to use sparse matrix methods -> maybe SPECTRA library?
        // auto eigvecs = es.eigenvectors();
        // ROFL_VAR5(vecsz, eigvals.rows(), eigvals.cols(), eigvecs.rows(), eigvecs.cols());
        // ROFL_VAR1(Hmat)

        /** Computing min eigencouple via Eigen library*/
        // ROFL_VAR1("Computing Eigenvalues and Eigenvectors");
        // Eigen::EigenSolver<SomUtils::MatD> es;
        // es.compute(Hmat);
        // auto eigvals = es.eigenvalues(); // TODO: check how to use sparse matrix methods -> maybe SPECTRA library?
        // auto eigvecs = es.eigenvectors();

        // ROFL_VAR2(eigvals, eigvecs);

        // Eigen::Index minRow, minCol;
        // lambdaOut = eigvals.real().minCoeff(&minRow, &minCol);

        // ROFL_VAR1(lambdaOut);

        // auto vOut = eigvecs.real().col(minRow);
        // ROFL_VAR2(vOut.rows(), vOut.cols());
        /** */

        /** Computing min eigencouple via Spectra library*/
        Eigen::SparseMatrix<double, Eigen::ColMajor> HmatSparse(Hmat.rows(), Hmat.cols());
        HmatSparse = Hmat.sparseView();
        // Eigen::EigenSolver<Eigen::SparseMatrix<double>> es;
        // es.compute(HmatSparse);
        // auto eigvals = es.eigenvalues();
        // auto eigvecs = es.eigenvectors();

        // Construct matrix operation object using the wrapper class DenseSymMatProd
        Spectra::SparseGenMatProd<double> op(HmatSparse);

        // Construct eigen solver object, requesting the largest three eigenvalues
        Spectra::GenEigsSolver<Spectra::SparseGenMatProd<double>> eigs(op, 1, HmatSparse.rows());

        // Initialize and compute
        eigs.init();
        int nconv = eigs.compute(Spectra::SortRule::SmallestReal);

        // Retrieve results
        Eigen::VectorXd eigvals;
        Eigen::MatrixXd eigvecs;
        if (eigs.info() == Spectra::CompInfo::Successful)
        {
            eigvals = eigs.eigenvalues().real();
            eigvecs = eigs.eigenvectors().real();
        }

        std::cout << "Eigenvalues found:\n"
                  << eigvals << std::endl;
        std::cout << "Eigenvectors found:\n"
                  << eigvecs << std::endl;

        auto vOut = eigvecs.real().col(0);

        /** */

        lambdaOut = eigvals(0);
        ROFL_VAR1("Get Rotations");
        ProbNext.getRotations(vOut, vRout);
        ProbNext.getTranslations(vOut, vTout);
        ProbNext.getScales(vOut, vLambdasOut);

        ProbNext.eigencheckHessianGenproc(lambdaOut, Rnext, vRout, Tnext, vTout, LambdasNext, vLambdasOut);

        // auto minusVrOut = vRout;
        // std::for_each(minusVrOut.begin(), minusVrOut.end(), [](SomUtils::MatD &x) { //^^^ take argument by reference: LAMBDA FUNCTION
        //     x *= -1;
        // });
        // ProbNext.eigencheckHessianGenproc(lambdaOut, Rnext, minusVrOut, Tnext, -vTout);

        if (lambdaOut > -1e-5)
        {
            // lambdaOut, vRout, vTout are already set before this check
            ROFL_VAR2(lambdaOut, "lambdaOut > 0 -> avoiding linesearch")
            return;
        }

        ROFL_VAR4(eigvals.rows(), eigvals.cols(), eigvecs.rows(), eigvecs.cols());

        /**
         * Linesearch for escaping saddle point
         */

        // // %Preparing linesearch
        // nrs_next = problem_struct_next.sz(1);
        // d = problem_struct_next.sz(2);
        // N = problem_struct_next.sz(3);

        Stiefel mani1(staircaseStepLevel, somSzNext.d_);
        mani1.ChooseParamsSet2();
        integer numoftypes = 3; // 2 i.e. (3D) Stiefel + Euclidean

        integer numofmani1 = somSzNext.n_; // num of Stiefel manifolds
        integer numofmani2 = 1;
        integer numofmani3 = 1;
        Euclidean mani2(staircaseStepLevel, somSzNext.n_);
        Euclidean mani3(numEdges_);
        ProductManifold ProdManiNext(numoftypes, &mani1, numofmani1, &mani2, numofmani2, &mani3, numofmani3);

        Vector xIn = ProdManiNext.RandominManifold(); //!! in other cases xIn would have been a pointer

        SomUtils::VecMatD Y0R(sz_.n_, SomUtils::MatD::Zero(staircaseStepLevel, sz_.d_));
        SomUtils::MatD Y0T(SomUtils::MatD::Zero(staircaseStepLevel, sz_.n_));
        SomUtils::MatD Y0Lambdas(SomUtils::MatD::Zero(numEdges_, 1));
        linesearchDummyLsom(costCurr_, Rnext, Tnext, LambdasNext, vRout, vTout, vLambdasOut, Y0R, Y0T, Y0Lambdas);

#ifdef SOM_DEBUG_DUMP // debug CSV dumps into the working directory (off by default)
        // ls Dummy debug: save on file scope
        {
            { // costCurr
                std::ofstream outfile;

                outfile.open("costCurr.csv", std::ios_base::trunc);
                outfile << costCurr_;
                outfile.close();
            }

            { // Rnext
                std::ofstream outfile;

                outfile.open("Rnext.csv", std::ios_base::trunc);
                if (!outfile.is_open())
                {
                    ROFL_VAR1("Error opening outfile")
                    ROFL_ASSERT(0);
                }
                for (int i = 0; i < sz_.n_; ++i)
                    outfile << Rnext[i].reshaped<Eigen::ColMajor>(Rnext[i].rows() * Rnext[i].cols(), 1) << std::endl;
                outfile.close();
            }

            { // Tnext
                std::ofstream outfile;

                outfile.open("Tnext.csv", std::ios_base::trunc);
                if (!outfile.is_open())
                {
                    ROFL_VAR1("Error opening outfile")
                    ROFL_ASSERT(0);
                }
                outfile << Tnext.reshaped<Eigen::ColMajor>(Tnext.rows() * Tnext.cols(), 1);
                outfile.close();
            }

            { // vRout
                std::ofstream outfile;

                outfile.open("vRout.csv", std::ios_base::trunc);
                if (!outfile.is_open())
                {
                    ROFL_VAR1("Error opening outfile")
                    ROFL_ASSERT(0);
                }
                for (int i = 0; i < sz_.n_; ++i)
                    outfile << vRout[i].reshaped<Eigen::ColMajor>(vRout[i].rows() * vRout[i].cols(), 1) << std::endl;
                outfile.close();
            }

            { // vTout
                std::ofstream outfile;

                outfile.open("vTout.csv", std::ios_base::trunc);
                if (!outfile.is_open())
                {
                    ROFL_VAR1("Error opening outfile")
                    ROFL_ASSERT(0);
                }
                outfile << vTout.reshaped<Eigen::ColMajor>(vTout.rows() * vTout.cols(), 1);
                outfile.close();
            }

            { // Y0R
                std::ofstream outfile;

                outfile.open("Y0R.csv", std::ios_base::trunc);
                if (!outfile.is_open())
                {
                    ROFL_VAR1("Error opening outfile")
                    ROFL_ASSERT(0);
                }
                for (int i = 0; i < sz_.n_; ++i)
                    outfile << Y0R[i].reshaped<Eigen::ColMajor>(Y0R[i].rows() * Y0R[i].cols(), 1) << std::endl;
                outfile.close();
            }

            { // Y0T
                std::ofstream outfile;

                outfile.open("Y0T.csv", std::ios_base::trunc);
                if (!outfile.is_open())
                {
                    ROFL_VAR1("Error opening outfile")
                    ROFL_ASSERT(0);
                }
                outfile << Y0T.reshaped<Eigen::ColMajor>(Y0T.rows() * Y0T.cols(), 1);
                outfile.close();
            }
        }
#endif

        Y0 = ProdManiNext.RandominManifold();
        // ROFL_VAR1(Y0T);

        { // EigToRopt scope for Y0

            int rotSz = somSzNext.p_ * somSzNext.d_;
            // int translSz = somSzNext.p_;

            int gElemIdx = 0;
            // fill result with computed gradient values: R
            for (int i = 0; i < sz_.n_; ++i)
            {
                // ROFL_VAR1(gElemIdx);
                // ROFL_VAR2("\n", rgR[gElemIdx]);
                // result->GetElement(gElemIdx).SetToIdentity(); // Ri
                // result->GetElement(gElemIdx).Print("Ri before assignment");

                Vector RnextROPT(staircaseStepLevel, sz_.d_);
                // RnextROPT.Initialize();
                realdp *GroptlibWriteArray = RnextROPT.ObtainWriteEntireData();
                for (int j = 0; j < rotSz; ++j)
                {
                    // ROFL_VAR2(i, j);
                    // RnextROPT.Print("RnextROPT before assignment");

                    // ROFL_VAR1(RnextROPT.GetElement(j, 0));

                    GroptlibWriteArray[j] = Y0R[i].reshaped(sz_.d_ * staircaseStepLevel, 1)(j);

                    // ROFL_VAR1("");
                    // RnextROPT.Print("RnextROPT after assignment");
                }
                RnextROPT.CopyTo(Y0.GetElement(gElemIdx));
                // result->GetElement(gElemIdx).Print("Riem. grad Ri after assignment");
                gElemIdx++;
            }

            // fill result with computed gradient values: T

            Vector TnextROPT(staircaseStepLevel, sz_.n_);
            realdp *GroptlibWriteArray = TnextROPT.ObtainWriteEntireData();
            for (int j = 0; j < staircaseStepLevel * sz_.n_; ++j)
            {
                // TnextROPT.Print("TnextROPT before assignment");

                // ROFL_VAR1(RnextROPT.GetElement(j, 0));

                GroptlibWriteArray[j] = Y0T.reshaped(sz_.n_ * staircaseStepLevel, 1)(j);

                // ROFL_VAR1("");
                // TnextROPT.Print("TnextROPT after assignment");
            }
            // TnextROPT.Print("line 1215");
            // Y0.GetElement(gElemIdx).Print("line 1216");
            TnextROPT.CopyTo(Y0.GetElement(gElemIdx));

            gElemIdx++;

            // fill result with computed gradient values: Lambdas
            Vector LambdasNextROPT(numEdges_);
            realdp *GroptlibWriteArray2 = LambdasNextROPT.ObtainWriteEntireData();
            for (int j = 0; j < numEdges_; ++j)
            {
                // TnextROPT.Print("TnextROPT before assignment");

                // ROFL_VAR1(RnextROPT.GetElement(j, 0));

                GroptlibWriteArray2[j] = LambdasNext.reshaped(numEdges_, 1)(j);

                // ROFL_VAR1("");
                // TnextROPT.Print("TnextROPT after assignment");
            }
            LambdasNextROPT.Print("LambdasNextROPT before assignment");
            Y0.GetElement(gElemIdx).Print("Y0.GetElement(gElemIdx) before LambdasNextROPT.CopyTo");
            LambdasNextROPT.CopyTo(Y0.GetElement(gElemIdx));
        } // end of EigToRopt scope for xIn
    }

    void LsomProblem::lsomPimHessianGenproc(double thresh,
                                            const SomUtils::VecMatD &R, const SomUtils::MatD &T, const SomUtils::MatD &Lambdas,
                                            Vector &Y0,
                                            bool armijo) const
    {
        // [Y_star, lambda, v] = rsom_pim_hessian_genproc( ...
        //     X, problem_struct_next, thr);
        // disp("v") // %just to remove unused variable warning
        // disp(v)
        // if lambda > 0
        //     disp("R, T eigenvals > 0: exiting staircase")
        // break;

        /////////////////////////////////////////////////////
        // if ~exist('thresh', 'var')
        //     thresh = 1e-6;
        // end

        // Rnext = cat_zero_rows_3d_array(X.R);
        // Tnext = cat_zero_row(X.T);
        // Xnext.R = Rnext;
        // Xnext.T = Tnext;
        // rhess_fun_han = @(u) hess_genproc(Xnext,u,problem_struct_next);
        int staircaseNextStepLevel = T.rows() + 1;
        ROFL_VAR1(staircaseNextStepLevel);
        SomUtils::VecMatD Rnext(sz_.n_, SomUtils::MatD::Zero(staircaseNextStepLevel, sz_.d_));
        SomUtils::catZeroRow3dArray(R, Rnext);
        SomUtils::MatD Tnext(SomUtils::MatD::Zero(staircaseNextStepLevel, sz_.n_));
        SomUtils::catZeroRow(T, Tnext);
        SomUtils::MatD LambdasNext = SomUtils::MatD::Zero(numEdges_, 1);
        LambdasNext = Lambdas;

        // stiefel_normalize_han = @(x) x./ (norm(x(:))); //Note: this is basically eucl_normalize_han

        // u_start.R = stiefel_randTangentNormVector(Rnext);
        SomUtils::VecMatD RnextTg(sz_.n_, SomUtils::MatD::Zero(staircaseNextStepLevel, sz_.d_));
        stiefelRandTgNormVector(Rnext, RnextTg);
        // u_start.R = stiefel_normalize(Rnext, u_start.R);
        SomUtils::VecMatD RnextTgNorm(sz_.n_, SomUtils::MatD::Zero(staircaseNextStepLevel, sz_.d_));
        SomUtils::normalizeEucl(RnextTg, RnextTgNorm);

        // u_start.T = rand(size(Tnext));
        auto TnextTg = SomUtils::MatD::Random(staircaseNextStepLevel, sz_.n_);
        // u_start.T = stiefel_normalize_han(u_start.T);
        SomUtils::MatD TnextTgNorm(SomUtils::MatD::Zero(staircaseNextStepLevel, sz_.n_));
        SomUtils::normalizeEucl(TnextTg, TnextTgNorm);

        // u_start.Lambda = rand(size(Lambdas_next));
        auto LambdasNextTg = SomUtils::MatD::Random(numEdges_, 1);
        // u_start.Lambda = stiefel_normalize_han(u_start.Lambda);
        SomUtils::MatD LambdasNextTgNorm(SomUtils::MatD::Zero(numEdges_, 1));
        SomUtils::normalizeEucl(LambdasNextTg, LambdasNextTgNorm);

        // [lambda_pim, v_pim] = pim_function_genproc(rhess_fun_han, u_start, stiefel_normalize_han, thresh);
        // disp('Difference between lambda*v_max and H(v_max) should be in the order of the tolerance:')
        double lambdaPim = 1e+6;
        SomUtils::VecMatD vPimR(sz_.n_, SomUtils::MatD::Zero(staircaseNextStepLevel, sz_.d_));
        SomUtils::MatD vPimT(SomUtils::MatD::Zero(staircaseNextStepLevel, sz_.n_));
        SomUtils::MatD vPimLambdas(SomUtils::MatD::Zero(numEdges_, 1));

        lsomPimFunctionGenproc(Rnext, Tnext, LambdasNext, RnextTgNorm, TnextTgNorm, LambdasNextTgNorm, lambdaPim, vPimR, vPimT, vPimLambdas);
        std::cout << "Difference between lambda_pim_after_shift*v_pim_after_shift"
                  << " and H_SH(v_pim_after_shift) should be in the order of the tolerance:" << std::endl;
        eigencheckHessianGenproc(lambdaPim, Rnext, vPimR, Tnext, vPimT, LambdasNext, vPimLambdas);
        ROFL_VAR1(lambdaPim)

        // if lambda_pim>0
        double highestNormEigenval = 1e+6;
        if (lambdaPim > 0)
        {
            std::cout << "lambdaPim " << lambdaPim << std::endl;
            double mu = 1.1 * lambdaPim;

            //     rhess_shifted_fun_han = @(u) hess_genproc_shifted(Xnext,u,mu,problem_struct_next);

            //     // %run shifted power iteration
            //     u_start_second_iter.R = stiefel_randTangentNormVector(Rnext);
            //     u_start_second_iter.R = stiefel_normalize(Rnext, u_start_second_iter.R);
            //     u_start_second_iter.T = rand(size(Tnext));
            //     u_start_second_iter.T = stiefel_normalize_han(u_start.T);
            //     [lambda_pim_after_shift, v_pim_after_shift] = pim_function_genproc( ...
            //         rhess_shifted_fun_han, u_start_second_iter, stiefel_normalize_han, thresh);
            SomUtils::VecMatD RnextTgShift(sz_.n_, SomUtils::MatD::Zero(staircaseNextStepLevel, sz_.d_));
            stiefelRandTgNormVector(Rnext, RnextTgShift);
            SomUtils::VecMatD RnextTgNormShift(sz_.n_, SomUtils::MatD::Zero(staircaseNextStepLevel, sz_.d_));
            SomUtils::normalizeEucl(RnextTgShift, RnextTgNormShift);

            auto TnextTgShift = SomUtils::MatD::Random(staircaseNextStepLevel, sz_.n_);
            SomUtils::MatD TnextTgNormShift(SomUtils::MatD::Zero(staircaseNextStepLevel, sz_.n_));
            SomUtils::normalizeEucl(TnextTgShift, TnextTgNormShift);

            auto LambdasNextTgShift = SomUtils::MatD::Random(numEdges_, 1);
            SomUtils::MatD LambdasNextTgNormShift(SomUtils::MatD::Zero(numEdges_, 1));
            SomUtils::normalizeEucl(LambdasNextTgShift, LambdasNextTgNormShift);

            SomUtils::VecMatD vPimRshift(sz_.n_, SomUtils::MatD::Zero(staircaseNextStepLevel, sz_.d_));
            SomUtils::MatD vPimTshift(SomUtils::MatD::Zero(staircaseNextStepLevel, sz_.n_));
            SomUtils::MatD vPimLambdasShift(SomUtils::MatD::Zero(numEdges_, 1));
            double lambdaPimShift = 1e+6; // "after" shift is intended
            lsomPimFunctionGenprocShifted(Rnext, Tnext, LambdasNext,
                                          RnextTgNorm, TnextTgNorm, LambdasNextTgNorm,
                                          mu, lambdaPimShift, vPimRshift, vPimTshift, vPimLambdasShift);

            //     disp(['Difference between lambda_pim_after_shift*v_pim_after_shift ' ...
            //         'and H_SH(v_pim_after_shift) should be in the order of the tolerance:'])
            //     eigencheck_hessian_genproc(lambda_pim_after_shift, v_pim_after_shift, ...
            //         rhess_shifted_fun_han);
            std::cout << "Difference between lambda_pim_after_shift*v_pim_after_shift"
                      << "and H_SH(v_pim_after_shift) should be in the order of the tolerance:" << std::endl;
            eigencheckHessianGenprocShifted(lambdaPimShift,
                                            Rnext, vPimRshift, Tnext, vPimTshift, LambdasNext, vPimLambdasShift,
                                            mu);
            ROFL_VAR1(lambdaPimShift)
            highestNormEigenval = lambdaPimShift + mu;
            std::cout << "Difference between (lambda_pim_after_shift + mu)*v_pim_after_shift"
                      << "and H_SH(v_pim_after_shift) should be in the order of the tolerance:" << std::endl;
            eigencheckHessianGenproc(highestNormEigenval,
                                     Rnext, vPimRshift, Tnext, vPimTshift, LambdasNext, vPimLambdasShift);
            ROFL_VAR1(highestNormEigenval)
            // ROFL_VAR3(highestNormEigenval, vPimRshift[0], vPimTshift);
            vPimR = vPimRshift;
            vPimT = vPimTshift;
            vPimLambdas = vPimLambdasShift;
            for (int i = 0; i < sz_.n_; ++i)
                ROFL_VAR2(i, vPimR[i])
            ROFL_VAR1(vPimT)
        }
        else
        {
            highestNormEigenval = lambdaPim;
        } // SMALL VERSION UP TO HERE!!

        if (highestNormEigenval > 0)
        {
            // lambdaPimOut = highestNormEigenval;
            // vPimRout = vPimRshift;
            // vPimTout = vPimTshift;
            ROFL_VAR2(highestNormEigenval, "hne > 0 -> avoiding linesearch")
            return;
        }

        //////!!!!/////!!!!
        // // %Preparing linesearch
        // nrs_next = problem_struct_next.sz(1);
        // d = problem_struct_next.sz(2);
        // N = problem_struct_next.sz(3);
        SomUtils::SomSize szNext(staircaseNextStepLevel, sz_.d_, sz_.n_);

        Stiefel mani1(staircaseNextStepLevel, szNext.d_);
        mani1.ChooseParamsSet2();
        integer numoftypes = 3; // 2 i.e. (3D) Stiefel + Euclidean

        integer numofmani1 = szNext.n_; // num of Stiefel manifolds
        integer numofmani2 = 1;
        integer numofmani3 = 1;
        Euclidean mani2(staircaseNextStepLevel, szNext.n_);
        Euclidean mani3(numEdges_);
        ProductManifold ProdManiNext(numoftypes, &mani1, numofmani1, &mani2, numofmani2, &mani3, numofmani3);

        Vector xIn = ProdManiNext.RandominManifold(); //!! in other cases xIn would have been a pointer

        // tuple_next.R = stiefelfactory(nrs_next, d, N);
        // tuple_next.T = euclideanfactory(nrs_next, N);
        // M = productmanifold(tuple_next);
        // step2.M = M;
        // step2.sz = [nrs_next, d, N];
        // step2.cost = @(x) cost_genproc(x, problem_struct_next);
        // step2.grad = @(x) grad_genproc(x, problem_struct_next);
        // step2.hess = @(x, u) hess_genproc(x, u, problem_struct_next);

        // // % alpha = min(lambdas_moved) + lambdas_max;
        // // % alpha_linesearch = 10; // %TODO: set this correctly
        // // % SDPLRval = 10; // %TODO: set this correctly

        // disp("Now performing linesearch...");
        // // %Note: first output param of linesearch() would be "stepsize"
        // [~, Y0] = linesearch_decrease(step2, ...
        //     Xnext, v_pim_after_shift, cost_genproc(Xnext,problem_struct_next));

        // lambda_pim_out = highest_norm_eigenval;
        // v_pim_out = v_pim_after_shift;

        if (armijo)
        {
            { // EigToRopt scope for xIn

                int rotSz = szNext.p_ * szNext.d_;
                // int translSz = szNext.p_;

                int gElemIdx = 0;
                // fill result with computed gradient values: R
                for (int i = 0; i < sz_.n_; ++i)
                {
                    // ROFL_VAR1(gElemIdx);
                    // ROFL_VAR2("\n", rgR[gElemIdx]);
                    // result->GetElement(gElemIdx).SetToIdentity(); // Ri
                    // result->GetElement(gElemIdx).Print("Ri before assignment");

                    Vector RnextROPT(staircaseNextStepLevel, sz_.d_);
                    // RnextROPT.Initialize();
                    realdp *GroptlibWriteArray = RnextROPT.ObtainWriteEntireData();
                    for (int j = 0; j < rotSz; ++j)
                    {
                        // ROFL_VAR2(i, j);
                        // RnextROPT.Print("RnextROPT before assignment");

                        // ROFL_VAR1(RnextROPT.GetElement(j, 0));

                        GroptlibWriteArray[j] = Rnext[i].reshaped(sz_.d_ * staircaseNextStepLevel, 1)(j);

                        // ROFL_VAR1("");
                        // RnextROPT.Print("RnextROPT after assignment");
                    }
                    RnextROPT.CopyTo(xIn.GetElement(gElemIdx));
                    // result->GetElement(gElemIdx).Print("Riem. grad Ri after assignment");
                    gElemIdx++;
                }

                // fill result with computed gradient values: T

                Vector TnextROPT(staircaseNextStepLevel, sz_.n_);
                realdp *GroptlibWriteArray = TnextROPT.ObtainWriteEntireData();
                for (int j = 0; j < staircaseNextStepLevel * sz_.n_; ++j)
                {
                    // TnextROPT.Print("TnextROPT before assignment");

                    // ROFL_VAR1(RnextROPT.GetElement(j, 0));

                    GroptlibWriteArray[j] = Tnext.reshaped(sz_.n_ * staircaseNextStepLevel, 1)(j);

                    // ROFL_VAR1("");
                    // TnextROPT.Print("TnextROPT after assignment");
                }
                TnextROPT.CopyTo(xIn.GetElement(gElemIdx));
                gElemIdx++;

                // fill result with computed gradient values: Lambdas
                Vector LambdasNextROPT(numEdges_);
                realdp *GroptlibWriteArray2 = LambdasNextROPT.ObtainWriteEntireData();
                for (int j = 0; j < numEdges_; ++j)
                {
                    // TnextROPT.Print("TnextROPT before assignment");

                    // ROFL_VAR1(RnextROPT.GetElement(j, 0));

                    GroptlibWriteArray2[j] = LambdasNext.reshaped(numEdges_, 1)(j);

                    // ROFL_VAR1("");
                    // TnextROPT.Print("TnextROPT after assignment");
                }
                LambdasNextROPT.CopyTo(xIn.GetElement(gElemIdx));
            } // end of EigToRopt scope for xIn

            linesearchArmijoROPTLIB(xIn, szNext, Y0);
        }
        else
        {
            SomUtils::VecMatD Y0R(sz_.n_, SomUtils::MatD::Zero(staircaseNextStepLevel, sz_.d_));
            SomUtils::MatD Y0T(SomUtils::MatD::Zero(staircaseNextStepLevel, sz_.n_));
            SomUtils::MatD Y0Lambdas(SomUtils::MatD::Zero(numEdges_, 1));
            linesearchDummyLsom(costCurr_, Rnext, Tnext, LambdasNext, vPimR, vPimT, vPimLambdas, Y0R, Y0T, Y0Lambdas);
            Y0 = ProdManiNext.RandominManifold();
            // ROFL_VAR1(Y0T);

            { // EigToRopt scope for Y0

                int rotSz = szNext.p_ * szNext.d_;
                // int translSz = szNext.p_;

                int gElemIdx = 0;
                // fill result with computed gradient values: R
                for (int i = 0; i < sz_.n_; ++i)
                {
                    // ROFL_VAR1(gElemIdx);
                    // ROFL_VAR2("\n", rgR[gElemIdx]);
                    // result->GetElement(gElemIdx).SetToIdentity(); // Ri
                    // result->GetElement(gElemIdx).Print("Ri before assignment");

                    Vector RnextROPT(staircaseNextStepLevel, sz_.d_);
                    // RnextROPT.Initialize();
                    realdp *GroptlibWriteArray = RnextROPT.ObtainWriteEntireData();
                    for (int j = 0; j < rotSz; ++j)
                    {
                        // ROFL_VAR2(i, j);
                        // RnextROPT.Print("RnextROPT before assignment");

                        // ROFL_VAR1(RnextROPT.GetElement(j, 0));

                        GroptlibWriteArray[j] = Y0R[i].reshaped(sz_.d_ * staircaseNextStepLevel, 1)(j);

                        // ROFL_VAR1("");
                        // RnextROPT.Print("RnextROPT after assignment");
                    }
                    RnextROPT.CopyTo(Y0.GetElement(gElemIdx));
                    // result->GetElement(gElemIdx).Print("Riem. grad Ri after assignment");
                    gElemIdx++;
                }

                // fill result with computed gradient values: T

                Vector TnextROPT(staircaseNextStepLevel, sz_.n_);
                realdp *GroptlibWriteArray = TnextROPT.ObtainWriteEntireData();
                for (int j = 0; j < staircaseNextStepLevel * sz_.n_; ++j)
                {
                    // TnextROPT.Print("TnextROPT before assignment");

                    // ROFL_VAR1(RnextROPT.GetElement(j, 0));

                    GroptlibWriteArray[j] = Y0T.reshaped(sz_.n_ * staircaseNextStepLevel, 1)(j);

                    // ROFL_VAR1("");
                    // TnextROPT.Print("TnextROPT after assignment");
                }
                // TnextROPT.Print("line 1215");
                // Y0.GetElement(gElemIdx).Print("line 1216");
                TnextROPT.CopyTo(Y0.GetElement(gElemIdx));
                gElemIdx++;

                // fill result with computed gradient values: Lambdas
                Vector LambdasNextROPT(numEdges_);
                realdp *GroptlibWriteArray2 = LambdasNextROPT.ObtainWriteEntireData();
                for (int j = 0; j < numEdges_; ++j)
                {
                    // TnextROPT.Print("TnextROPT before assignment");

                    // ROFL_VAR1(RnextROPT.GetElement(j, 0));

                    GroptlibWriteArray2[j] = LambdasNext.reshaped(numEdges_, 1)(j);

                    // ROFL_VAR1("");
                    // TnextROPT.Print("TnextROPT after assignment");
                }
                LambdasNextROPT.CopyTo(Y0.GetElement(gElemIdx));
            } // end of EigToRopt scope for xIn
        }
    }

    void LsomProblem::linesearchArmijoROPTLIB(const Vector &xIn, const SomUtils::SomSize &somSzLocal, Vector &Y0) const
    {
        ROFL_VAR1("Running linesearchArmijoROPTLIB()")
        Stiefel mani1(somSzLocal.p_, somSzLocal.d_);
        mani1.ChooseParamsSet2();
        integer numoftypes = 2; // 2 i.e. (3D) Stiefel + Euclidean

        integer numofmani1 = somSzLocal.n_; // num of Stiefel manifolds
        integer numofmani2 = 1;
        Euclidean mani2(somSzLocal.p_, somSzLocal.n_);
        ProductManifold ProdMani(numoftypes, &mani1, numofmani1, &mani2, numofmani2);

        LsomProblem ProbLS(somSzLocal, tijs_, edges_);
        ProbLS.SetDomain(&ProdMani);

        std::cout << "cost of LS input " << ProbLS.f(xIn) << std::endl; // x cost

        xIn.Print("Printing xIn inside linesearchArmijoROPTLIB()");

        ROPTLIB::RNewton *RNewtonSolver = new RNewton(&ProbLS, &xIn); // USE INITGUESS HERE!
        RNewtonSolver->Verbose = ITERRESULT;                          // TODO: comment this to remove some output

        PARAMSMAP solverParams = {std::pair<std::string, double>("Max_Inner_Iter", 1)};
        RNewtonSolver->SetParams(solverParams);
        RNewtonSolver->CheckParams();

        RNewtonSolver->LineSearch_LS = LSSM_ARMIJO;
        RNewtonSolver->LinesearchInput = &SomUtils::LinesearchInput;
        // LinesearchInput(iter, x1, eta1, stepsize, initialslope, Prob, this)
        // RNewtonSolver->IsPureLSInput = false;
        // RNewtonSolver->StopPtr = &MyStop;
        // RNewtonSolver->Max_Iteration = 25; // should be the same as the default one

        RNewtonSolver->Run();

        RNewtonSolver->GetXopt().Print("Xopt");

        Y0 = RNewtonSolver->GetXopt();

        std::cout << "cost of LS output " << RNewtonSolver->Getfinalfun() << std::endl; // x cost
    }

    // void LsomProblem::stiefelRetractionQR(const SomUtils::VecMatD &x, const SomUtils::VecMatD &e, SomUtils::VecMatD &rxe) const
    // {
    //     // N = size(x, 3);
    //     // p = size(x, 2);
    //     // if N > 1
    //     //     rxe = zeros(size(x));
    //     //     for ii = 1 : N
    //     //         x_ii = x( :, :, ii);
    //     //         e_ii = e( :, :, ii);
    //     //         [ Q, R ] = qr(x_ii + e_ii);
    //     //         rxe( :, :, ii) = R;
    //     //     end
    //     // else % rxe = zeros(size(x));
    //     //     [ Q, R ] = qr(x + e);
    //     //     rxe = R;
    //     // end
    // }

    // void LsomProblem::QRunique(const SomUtils::MatD &a, SomUtils::MatD &Q, SomUtils::MatD &R) const
    // {
    //     // [q, r] = qr(A(:, :, k), 0);

    //     // % [q,r] = QR(a) performs a QR decomposition on m-by-n matrix a such that a = q*r.
    //     // The factor r is an m-by-n upper triangular matrix and
    //     // q is an m-by-m unitary matrix.

    //     R.setIdentity(); // TODO: add R computation

    //     int m = a.rows();
    //     int n = a.cols();

    //     Eigen::ColPivHouseholderQR<SomUtils::MatD> qr(a);
    //     SomUtils::MatD q = qr.matrixQ();
    //     Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> r = qr.matrixQR().triangularView<Eigen::Upper>();

    //     // ROFL_ASSERT_VAR4(SomUtils::isEqualFloats(a, q * r), SomUtils::isEqualFloats(a, q * r), a, q, r);
    //     // ROFL_ASSERT(r.isUpperTriangular() && r.rows() == m && r.cols() == n);
    //     ROFL_ASSERT(q.isUnitary() && q.rows() == m && q.cols() == m);

    //     // % In the real case, s holds the signs of the diagonal entries of R.
    //     // % In the complex case, s holds the unit-modulus phases of these
    //     // % entries. In both cases, d = diag(s) is a unitary matrix, and
    //     // % its inverse is d* = diag(conj(s)).
    //     // s = sign(diag(r));

    //     // % Since a = qr (with 'a' the slice of A currently being processed),
    //     // % it is also true that a = (qd)(d*r). By construction, qd still has
    //     // % orthonormal columns, and d*r has positive real entries on its
    //     // % diagonal, /unless/ s contains zeros. The latter can only occur if
    //     // % slice a does not have full column rank, so that the decomposition
    //     // % is not unique: we make an arbitrary choice in that scenario.
    //     // % While exact zeros are unlikely, they may occur if, for example,
    //     // % the slice a contains repeated columns, or columns that are equal
    //     // % to zero. If an entry should be mathematically zero but is only
    //     // % close to zero numerically, then it is attributed an arbitrary
    //     // % sign dictated by the numerical noise: this is also fine.
    //     // s(s == 0) = 1;

    //     SomUtils::MatD rDiag = r.diagonal();
    //     SomUtils::MatD s = rDiag;
    //     for (int i = 0; i < rDiag.size(); ++i)
    //     {
    //         if (rDiag(i, 0) >= 0)
    //             s(i, 0) = 1;
    //         else
    //             s(i, 0) = -1;
    //     }

    //     // Q(:, :, k) = bsxfun(@times, q, s.');
    //     for (int i = 0; i < Q.rows(); ++i)
    //     {
    //         for (int j = 0; j < Q.cols(); ++j)
    //         {
    //             auto sTransp = s.transpose();
    //             Q(i, j) = q(i, j) * sTransp(0, j);
    //         }
    //     }

    //     // R(:, :, k) = bsxfun(@times, r, conj(s));
    //     for (int i = 0; i < R.rows(); ++i)
    //     {
    //         for (int j = 0; j < R.cols(); ++j)
    //         {
    //             // TODO: add complex s case
    //             // auto sConj = s.conjugate();
    //             R(i, j) = R(i, j) * s(i, 0);
    //         }
    //     }
    //     // TODO: add complex s case
    //     // ROFL_ASSERT(SomUtils::isEqualFloats(R.imag(), SomUtils::MatD::Zero(R.imag().rows(), R.imag().cols())))
    //     // R = R.real();
    // }

    void LsomProblem::QRunique(const SomUtils::VecMatD &A, SomUtils::VecMatD &Q, SomUtils::VecMatD &R) const
    {
        // [m, n, N] = size(A);
        // if m >= n % A (or its slices) has more rows than columns
        //     Q = zeros(m, n, N, class(A));
        //     R = zeros(n, n, N, class(A));
        // else
        //     Q = zeros(m, m, N, class(A));
        //     R = zeros(m, n, N, class(A));
        // end

        int m = A[0].rows();
        int n = A[0].cols();
        int N = A.size();
        if (m >= n)
        {
            Q.resize(N, SomUtils::MatD::Zero(m, n));
            R.resize(N, SomUtils::MatD::Zero(n, n));
        }
        else
        {
            Q.resize(N, SomUtils::MatD::Zero(m, m));
            R.resize(N, SomUtils::MatD::Zero(m, n));
        }

        // for k = 1 : N
        // ...

        for (int i = 0; i < N; ++i)
        {
            ROFL_ASSERT(A[i].rows() == m && A[i].cols() == n)
            SomUtils::qrUnique(A[i], Q[i], R[i]);
        }
    }

    bool LsomProblem::checkIsOn3dStiefel(const SomUtils::VecMatD &m) const
    {
        int p = m[0].rows();
        int d = m[0].cols();

        int n = m.size();

        for (int i = 0; i < n; ++i)
        {
            ROFL_ASSERT(m[i].rows() == p && m[i].cols() == d)

            // ROFL_VAR1("Calling SomUtils::isEqualFloats()")
            if (!checkIsOnStiefel(m[i]))
                return false;
        }
        return true;
    }

    bool LsomProblem::checkIsOnStiefel(const SomUtils::MatD &m) const
    {
        int p = m.rows();
        int d = m.cols();

        // ROFL_VAR1("Calling SomUtils::isEqualFloats()")

        return SomUtils::isEqualFloats(m.transpose() * m, SomUtils::MatD::Identity(d, d));
    }

    void LsomProblem::stiefelRetractionQR(const SomUtils::VecMatD &x, const SomUtils::VecMatD &e, SomUtils::VecMatD &rxe, double t) const
    {
        // function Y = retraction_qr(X, U, t)
        //     % It is necessary to call qr_unique rather than simply qr to ensure
        //     % this is a retraction, to avoid spurious column sign flips.
        //     if nargin < 3
        //         Y = qr_unique(X + U);
        //     else
        //         Y = qr_unique(X + t*U);
        //     end
        // end

        ROFL_ASSERT_VAR2(checkIsStiefelTg(x, e), x[0], e[0])

        SomUtils::VecMatD rTmp(sz_.n_);
        SomUtils::VecMatD xeSum(sz_.n_, SomUtils::MatD::Zero(x[0].rows(), x[0].cols()));
        SomUtils::VecMatD te = e;
        std::for_each(te.begin(), te.end(), [t](SomUtils::MatD &x) { //^^^ take argument by reference: LAMBDA FUNCTION
            // ROFL_VAR1(alpha)
            x *= t;
        });
        std::transform(x.begin(), x.end(), te.begin(), xeSum.begin(), std::plus<SomUtils::MatD>());
        QRunique(xeSum, rxe, rTmp); // rTmp is unused; rxe comes out from Q in QR decomposition and is the function's output
        //!! line above would need SomUtils::qrUnique() with sz_.n_ = 1

        // for (int i = 0; i < sz_.n_; ++i)
        // {
        //     ROFL_VAR3(i, xeSum[i], rxe[i])
        // }
        ROFL_ASSERT(checkIsOn3dStiefel(rxe))

        // for (int i = 0; i < sz_.n_; ++i)
        // {
        // ROFL_VAR2(i, "Equal to matlab stiefel retraction qr?")
        // std::cout << std::endl
        //           << "x[i]" << std::endl;
        // std::cout << std::endl
        //           << x[i] << std::endl;
        // std::cout << std::endl
        //           << "e[i]" << std::endl;
        // std::cout << std::endl
        //           << e[i] << std::endl;
        // std::cout << std::endl
        //           << "rxe[i]" << std::endl;
        // std::cout << std::endl
        //           << rxe[i] << std::endl;
        // }
    }

    void LsomProblem::euclRetraction(const SomUtils::MatD &x, const SomUtils::MatD &d, SomUtils::MatD &y, double t) const
    {
        ROFL_ASSERT_VAR4(y.rows() == x.rows() && y.rows() == d.rows(), y.rows(), x.rows(), y.rows(), d.rows())
        ROFL_ASSERT(y.cols() == x.cols() && y.cols() == d.cols())
        y = x + t * d;
    }

    void LsomProblem::stiefelRetractionPolar(const SomUtils::MatD &xIn, const SomUtils::MatD &e, SomUtils::MatD &rxe, double t) const
    {

        // else %     rxe = zeros(size(x));
        //     i_p = eye(p,p);
        //     snd_term = inv(sqrtm((i_p + e' * e)));
        //     rxe = (x + e)*snd_term;
        // end

        ROFL_ASSERT(xIn.rows() == e.rows() && xIn.rows() == rxe.rows())
        ROFL_ASSERT(xIn.cols() == e.cols() && xIn.cols() == rxe.cols())

        // rxe.setZero();
        // SomUtils::MatD Ip(SomUtils::MatD::Identity(sz_.p_, sz_.p_));
        // ROFL_VAR3(Ip, e, e.transpose() * e);
        // SomUtils::MatD sndTerm = (Ip + e.transpose() * e).sqrt().inverse();
        // rxe = (xIn + e) * sndTerm;

        // [u, s, v] = svd(Y(:, :, kk), 'econ'); %#ok
        // Y(:, :, kk) = u*v';

        Eigen::JacobiSVD<SomUtils::MatD> svd(xIn + e, Eigen::ComputeFullV | Eigen::ComputeFullU); // TODO: ComputeFullV flag can probably be removed
        auto U = svd.matrixU();
        auto V = svd.matrixV();
        // ROFL_VAR3(xIn + e, U, V)
        rxe = U * V.transpose();
        // Assert check that new element is still on Stiefel
        ROFL_ASSERT(((rxe.transpose() * rxe) - SomUtils::MatD::Identity(sz_.d_, sz_.d_)).cwiseAbs().maxCoeff() < 1e-6);
    }

    void LsomProblem::stiefelRetractionPolar(const SomUtils::VecMatD &xIn, const SomUtils::VecMatD &e, SomUtils::VecMatD &rxe, double t) const
    {
        // N = size(x, 3);
        // p = size(x, 2);

        // if N> 1
        //     rxe = zeros(size(x));
        //     i_p = eye3d(p, p, N);
        //     for ii = 1 : N
        //         x_ii = x( :, :, ii);
        //         e_ii = e( :, :, ii);
        //         snd_term_ii = inv(sqrtm((i_p(:,:,ii) + e_ii' * e_ii)));
        //         rxe(:,:,ii) = (x_ii + e_ii)*snd_term_ii;
        //     end

        for (int i = 0; i < sz_.n_; ++i)
        {
            stiefelRetractionPolar(xIn[i], e[i], rxe[i]);
        }
    }

    void LsomProblem::linesearchDummyLsom(const double costInit,
                                          const SomUtils::VecMatD &xRin, const SomUtils::MatD &xTin, const SomUtils::MatD &xLambdasIn,
                                          const SomUtils::VecMatD &vRin, const SomUtils::MatD &vTin, const SomUtils::MatD &vLambdasIn,
                                          SomUtils::VecMatD &Y0R, SomUtils::MatD &Y0T, SomUtils::MatD &Y0Lambdas,
                                          bool qr) const
    {
        ROFL_VAR1("Running linesearchDummyLsom()")

        int nrs = xTin.rows();
        SomUtils::SomSize szNext(nrs, sz_.d_, sz_.n_);

        Y0R = xRin;
        Y0T = xTin;
        Y0Lambdas = xLambdasIn;

        SomUtils::VecMatD Y0Rtry = Y0R;
        SomUtils::MatD Y0Ttry = Y0T;
        SomUtils::MatD Y0LambdasTry = Y0Lambdas;

        int maxLsSteps = 25;            // TODO: add this as param
        double contractionFactor = 0.5; // TODO: add this as param

        SomUtils::MatD vVec(
            SomUtils::MatD::Zero(
                vRin[0].rows() * vRin[0].cols() * vRin.size() +
                    vTin.rows() * vTin.cols() +
                    vLambdasIn.rows() * vLambdasIn.cols(),
                1));
        vectorizeRTLambdas(vRin, vTin, vLambdasIn, vVec);

        double dnorm = vVec.norm();

        ROFL_VAR1(dnorm);

        double initialStepsize = dnorm;
        double alpha = initialStepsize / dnorm;
        double f0 = costInit;

        SomUtils::VecMatD alphaVrIn = vRin;
        std::for_each(alphaVrIn.begin(), alphaVrIn.end(), [alpha](SomUtils::MatD &x) { //^^^ take argument by reference: LAMBDA FUNCTION
            // ROFL_VAR1(alpha)
            x *= alpha;
        });
        if (qr)
            stiefelRetractionQR(xRin, alphaVrIn, Y0Rtry);
        else
            stiefelRetractionPolar(xRin, alphaVrIn, Y0Rtry);
        // ROFL_VAR1(Y0R[0]);

        SomUtils::MatD alphaVtIn = alpha * vTin;

        euclRetraction(xTin, alphaVtIn, Y0Ttry);
        // ROFL_VAR1(Y0T)

        SomUtils::MatD alphaVlambdasIn = alpha * vLambdasIn;
        euclRetraction(xLambdasIn, alphaVlambdasIn, Y0LambdasTry);

        double newf = costEigen(Y0Rtry, Y0Ttry, Y0LambdasTry);

        if (reluScaleCompensation_)
            newf = costEigenRelu(Y0Rtry, Y0Ttry, Y0LambdasTry);
        ROFL_VAR2(newf, f0)

        int costEvaluations = 1;

        while (newf >= f0)
        {
            // Reduce the step size,
            alpha *= contractionFactor;

            // and look closer down the line.
            alphaVrIn = vRin;
            // ROFL_VAR1(alpha)
            std::for_each(alphaVrIn.begin(), alphaVrIn.end(), [alpha](SomUtils::MatD &x) { //^^^ take argument by reference: LAMBDA FUNCTION
                // ROFL_VAR1(alpha)
                x *= alpha;
            });
            alphaVtIn = alpha * vTin;
            alphaVlambdasIn = alpha * vLambdasIn;

            if (qr)
                stiefelRetractionQR(xRin, alphaVrIn, Y0Rtry);
            else
                stiefelRetractionPolar(xRin, alphaVrIn, Y0Rtry);

            euclRetraction(xTin, alphaVtIn, Y0Ttry);

            euclRetraction(xLambdasIn, alphaVlambdasIn, Y0LambdasTry);

            if (reluScaleCompensation_)
                newf = costEigenRelu(Y0Rtry, Y0Ttry, Y0LambdasTry);
            else
                newf = costEigen(Y0Rtry, Y0Ttry, Y0LambdasTry);

            ROFL_VAR2(newf, f0)

            costEvaluations++;

            // make sure we don't run out of budget.
            if (costEvaluations >= maxLsSteps)
                break;
        }

        if (newf <= f0)
        {
            // accept step
            Y0R = Y0Rtry;
            Y0T = Y0Ttry;
            Y0Lambdas = Y0LambdasTry;
        }
    }

    ////////////////////////////////////////RECOVERY////////////////////////////////////////

    void LsomProblem::computeNodeDegrees(Eigen::ArrayXi &nodeDegrees) const
    {
        ROFL_ASSERT(nodeDegrees.rows() == sz_.n_)

        Eigen::MatrixXi adjMat(Eigen::MatrixXi::Zero(sz_.n_, sz_.n_));
        makeAdjMatFromEdges(adjMat);

        ROFL_VAR1(adjMat)

        nodeDegrees.setZero();
        nodeDegrees = adjMat.colwise().sum();
    }

    void LsomProblem::makeTedges(const SomUtils::MatD &T, SomUtils::MatD &Tedges, SomUtils::MatD &T1offset) const
    {
        int nrs = T.rows();
        Tedges.setZero();
        ROFL_ASSERT(Tedges.rows() == nrs && Tedges.cols() == numEdges_)
        for (int e = 0; e < numEdges_; ++e)
        {
            int ii = edges_(e, 0) - 1;
            int jj = edges_(e, 1) - 1;

            Tedges.col(e) = T.col(ii) - T.col(jj);
        }

        ROFL_ASSERT(T1offset.rows() == nrs && T1offset.cols() == 1)
        T1offset = T.col(src_);
    }

    void LsomProblem::makeTedges(const SomUtils::MatD &T, SomUtils::MatD &Tedges) const
    {
        int nrs = T.rows();
        Tedges.setZero();
        ROFL_ASSERT(Tedges.rows() == nrs && Tedges.cols() == numEdges_)
        for (int e = 0; e < numEdges_; ++e)
        {
            int ii = edges_(e, 0) - 1;
            int jj = edges_(e, 1) - 1;

            Tedges.col(e) = T.col(ii) - T.col(jj);
        }
        // ROFL_VAR2(T, Tedges)
    }

    void LsomProblem::POCRotateToMinimizeLastEntries(const SomUtils::MatD &x, SomUtils::MatD &Qtransp) const
    {
        Eigen::JacobiSVD<SomUtils::MatD> svd(x * x.transpose(), Eigen::ComputeFullV | Eigen::ComputeFullU); // TODO: ComputeFullV flag can probably be removed
        auto Q = svd.matrixU();
        Qtransp = Q.transpose();
    }

    void LsomProblem::makeTij1j2sEdges(int nodeId, const Eigen::ArrayXi &nodeDegrees, const SomUtils::MatD &Tedges, const SomUtils::MatD &Tijs,
                                       SomUtils::MatD &Tij1j2, SomUtils::MatD &Tij1j2tilde) const
    {
        ROFL_VAR1("makeTij1j2sEdges START")
        ROFL_VAR1(Tedges)

        // num_rows_T = size(T_edges, 1);
        int numRowsT = Tedges.rows();
        // % nrs = params.nrs;
        // d = params.d;
        auto nodeDeg = nodeDegrees(nodeId); // usually equal to low deg

        ROFL_ASSERT(Tij1j2.rows() == sz_.d_ && Tij1j2.cols() == nodeDeg)
        // SomUtils::MatD Tij1j2 = SomUtils::MatD::Zero(sz_.d_, nodeDeg);
        ROFL_ASSERT(Tij1j2tilde.rows() == numRowsT && Tij1j2tilde.cols() == nodeDeg)
        // SomUtils::MatD Tij1j2_tilde = SomUtils::MatD::Zero(num_rows_T, node_deg);

        Tij1j2.setZero();
        Tij1j2tilde.setZero();

        int found = 0;
        for (int e = 0; e < edges_.rows(); ++e)
        {
            auto eI = edges_(e, 0) - 1;
            // % e_j = edges(e, 2);
            if (eI == nodeId)
            {
                Tij1j2.col(found) = Tijs.col(e); // not tijs_ !!
                Tij1j2tilde.col(found) = -Tedges.col(e);
                found++;
            }
        }
        ROFL_ASSERT_VAR3(found == nodeDeg, nodeId, found, nodeDeg)

        ROFL_VAR1("makeTij1j2sEdges END")
        // ROFL_VAR2(Tij1j2, Tij1j2tilde)
    }

    void LsomProblem::orthComplement(const SomUtils::MatD &v, SomUtils::MatD &vOrth) const
    {
        // %Compute a basis for the orthogonal complement to the columns of v, i.e.,
        // %vOrth'*v=0

        // r=size(v,2);
        int r = v.cols();
        // [U,S,V]=svd(v);
        Eigen::JacobiSVD<SomUtils::MatD> svd(v, Eigen::ComputeThinV | Eigen::ComputeFullU); // TODO: ComputeFullV flag can probably be removed
        auto U = svd.matrixU();
        // vOrth=U(:,r+1:end);
        vOrth = U.block(0, r, U.rows(), U.cols() - r);
    }

    void LsomProblem::orthCompleteBasis(const SomUtils::MatD &Q, SomUtils::MatD &Qout) const
    {
        // %Complete the columns of Q (assumed orthonormal) to an orthonormal basis.
        Qout = Q;
        // [n,p]=size(Q);
        int n = Q.rows();
        int p = Q.cols();

        // [U,~,V]=svd([Q zeros(n,n-p)]);
        SomUtils::MatD Qpadded = SomUtils::MatD::Zero(n, n);
        Qpadded.block(0, 0, n, p) = Q;
        Eigen::JacobiSVD<SomUtils::MatD> svd(Qpadded, Eigen::ComputeFullV | Eigen::ComputeFullU); // TODO: ComputeFullV flag can probably be removed
        auto U = svd.matrixU();
        auto V = svd.matrixV();

        // Q=U*V';
        Qout = U * V.transpose();

        // %impose positive det(Q) (if Q is square) by flipping sign of last added
        // %column (if necessary)
        // if det(Q)<0 && p<n
        //     Q(:,end)=-Q(:,end);
        if (Qout.determinant() < 0 && p < n)
            Qout.col(Qout.cols() - 1) *= -1.0;
    }

    void LsomProblem::fliplr(const SomUtils::MatD &Ain, SomUtils::MatD &Aout) const
    {
        ROFL_ASSERT(Ain.rows() == Aout.rows() && Ain.cols() == Aout.cols())
        int ncols = Ain.cols();
        for (int i = 0; i < ncols; ++i)
        {
            Aout.col(i) = Ain.col(ncols - i - 1);
        }
    }

    void LsomProblem::flipud(const SomUtils::MatD &Ain, SomUtils::MatD &Aout) const
    {
        ROFL_ASSERT(Ain.rows() == Aout.rows() && Ain.cols() == Aout.cols())
        int nrows = Ain.rows();
        for (int i = 0; i < nrows; ++i)
        {
            Aout.row(i) = Ain.row(nrows - i - 1);
        }
    }

    void LsomProblem::align2d(const SomUtils::MatD &v, SomUtils::MatD &Qx) const
    {
        // Q=fliplr(orthComplement(v));
        SomUtils::MatD ocv = SomUtils::MatD::Zero(4, 2); // TODO: dynamic size
        orthComplement(v, ocv);
        SomUtils::MatD Q = SomUtils::MatD::Zero(ocv.rows(), ocv.cols());
        fliplr(ocv, Q);
        ROFL_VAR1("align2d first part")
        ROFL_VAR3(v, ocv, Q)

        // Qx=flipud(orthCompleteBasis(Q)');
        SomUtils::MatD ocb = SomUtils::MatD::Zero(4, 4); // TODO: dynamic size
        orthCompleteBasis(Q, ocb);
        Qx.resize(ocb.cols(), ocb.rows()); // NOT an error!!
        flipud(ocb.transpose(), Qx);
        ROFL_VAR1("align2d second part")
        ROFL_VAR2(ocb, Qx)
    }

    void LsomProblem::procrustesRb(const SomUtils::MatD &c, const SomUtils::MatD &q, SomUtils::MatD &RbEst) const
    {
        // [U,~,V]=svd(c*q');
        Eigen::JacobiSVD<SomUtils::MatD> svd(c * q.transpose(), Eigen::ComputeFullU | Eigen::ComputeFullV); // TODO: ComputeFullV flag can probably be removed
        auto U = svd.matrixU();
        auto V = svd.matrixV();

        // RbEst=U*diag([1 det(U*V')])*V';
        SomUtils::MatD tmp(SomUtils::MatD::Identity(2, 2));
        tmp(1, 1) = (U * V.transpose()).determinant();
        RbEst = U * tmp * V.transpose();

        ROFL_VAR1("procrustesRb output")
        ROFL_VAR3(c, q, RbEst);
    }

    void LsomProblem::recoverRiTilde(const SomUtils::MatD &RiTilde2, const SomUtils::MatD &Tijtilde,
                                     SomUtils::MatD &RiTildeEst1, SomUtils::MatD &RiTildeEst2) const
    {
        // PARAMS IN: Qx_edges*R_i_tilde2, Tij1j2_tilde
        ROFL_VAR1("Start of recoverRiTilde")
        ROFL_VAR2(RiTilde2, Tijtilde)

        // Qx = align2d(Tijtilde);
        SomUtils::MatD Qx(SomUtils::MatD::Zero(sz_.p_, sz_.p_));
        align2d(Tijtilde, Qx); // !! resizing of Qx happens inside align2d()

        // QxRitilde2Bot = Qx(3 : 4, :) * Ritilde2;
        ROFL_VAR2(Qx, RiTilde2)
        if (RiTilde2.rows() != Qx.cols() || Qx.rows() < 4)
        {
            ROFL_VAR1(".block() error avoided")
            RiTildeEst1 = RiTilde2;
            RiTildeEst2 = -RiTilde2;
            return;
        }
        auto QxRiTilde2bot = Qx.block(2, 0, 2, Qx.cols()) * RiTilde2;

        // [ U, ~, ~] = svd(QxRitilde2Bot, 'econ');
        Eigen::JacobiSVD<SomUtils::MatD> svd(QxRiTilde2bot, Eigen::ComputeThinU);
        auto U = svd.matrixU();

        // c = U( :, 2);
        auto c = U.col(1);

        // QLastRight = Qx(3 : 4, 4)';
        auto QLastRightT = Qx.block(2, 3, 2, 1);
        // auto QLastRight = QLastRightT.transpose();

        // RbEst = procrustesRb(c, QLastRight');
        SomUtils::MatD RbEst(SomUtils::MatD::Zero(2, 2));
        procrustesRb(c, QLastRightT, RbEst);

        // RitildeEst1 = Qx' * blkdiag(eye(2),-RbEst') * Qx * Ritilde2;
        SomUtils::MatD tmp1(SomUtils::MatD::Identity(4, 4));
        tmp1.block(2, 2, 2, 2) = -RbEst.transpose();
        RiTildeEst1 = Qx.transpose() * tmp1 * Qx * RiTilde2;

        // RitildeEst2=Qx'*blkdiag(eye(2),RbEst')*Qx*Ritilde2;
        SomUtils::MatD tmp2(SomUtils::MatD::Identity(4, 4));
        tmp2.block(2, 2, 2, 2) = RbEst.transpose();
        RiTildeEst2 = Qx.transpose() * tmp2 * Qx * RiTilde2;

        ROFL_VAR1("recoverRiTilde input")
        ROFL_VAR2(RiTilde2, Tijtilde)
        ROFL_VAR1("recoverRiTilde output")
        ROFL_VAR2(RiTildeEst1, RiTildeEst2)
    }

    void LsomProblem::dijkstraBT(int src, int n,
                                 const std::vector<int> &prev,
                                 std::vector<std::vector<int>> &list) const
    {
        list.clear();
        list.resize(n);

        for (int i = 0; i < n; ++i)
        {
            list[i].push_back(src);

            if (i == src)
            {
                continue;
            }
            int curr = prev[i];
            int currIdx = i;
            do
            {
                // ROFL_VAR3(i, curr, prev[curr]);
                if (curr != src)
                    list[i].insert(list[i].begin() + 1, curr);
                currIdx = curr;
                curr = prev[curr];
            } while (currIdx != src);

            // list[i].pop_back();

            list[i].push_back(i);
        }
    }

    void LsomProblem::dijkstraBTedges(int src, int n,
                                      const std::vector<int> &prev, const Eigen::MatrixXi &edges,
                                      std::vector<std::vector<int>> &listEdges) const
    {
        std::vector<std::vector<int>> listNodes;
        dijkstraBT(src, n, prev, listNodes);

        listEdges.clear();
        listEdges.resize(n);

        // for each node
        for (int i = 0; i < n; ++i)
        {
            if (i == src)
                continue;

            auto listNodeI = listNodes[i];

            // run through node list (of i-th node)
            for (int j = 0; j < listNodeI.size() - 1; ++j)
            {
                int idxI = listNodeI[j] + 1;     //+1!!
                int idxJ = listNodeI[j + 1] + 1; //+1!!

                // add edges
                bool addedEdge = false;
                for (int k = 0; k < edges.rows(); ++k)
                {
                    if (edges(k, 0) == idxI && edges(k, 1) == idxJ)
                    {
                        listEdges[i].push_back(k);
                        addedEdge = true;
                        break;
                    }
                }
                ROFL_ASSERT(addedEdge)
            }
        }
    }

    void LsomProblem::dijkstraSP(int n, int src,
                                 const Eigen::MatrixXi &adjmat,
                                 std::vector<double> &dist, std::vector<int> &prev) const
    {
        struct Vertex
        {
            int index;

            Vertex() : index(-1) {}

            Vertex(int idx) : index(idx) {}

            ~Vertex() {}
        };

        // function Dijkstra(Graph, source):

        // for each vertex v in Graph.Vertices:
        //     dist[v] ← INFINITY
        //     prev[v] ← UNDEFINED
        //     add v to Q

        dist.clear();
        prev.clear();
        dist.assign(n, INFINITY);
        prev.assign(n, nan("nan"));
        std::vector<Vertex> q(n);
        for (int i = 0; i < n; ++i)
        {
            Vertex qI(i);
            q[i] = qI;
        }

        // ROFL_VAR1("dist, prev init")
        // for (int i = 0; i < dist.size(); ++i)
        // {
        //     ROFL_VAR2(dist[i], prev[i]);
        // }

        // dist[source] ← 0

        dist[src] = 0.0;

        // while Q is not empty:
        while (!q.empty())
        {
            // ROFL_VAR1(q.size());

            //     u ← vertex in Q with minimum dist[u]
            Vertex uVert;
            double mindist = INFINITY;
            int u = -1;
            int iToErase = -1;
            for (int i = 0; i < q.size(); ++i)
            {
                auto qI = q[i];
                // ROFL_VAR2(i, qI.index)
                if (dist[qI.index] < mindist)
                {
                    iToErase = i;
                    // ROFL_VAR1("Saving i, qI.index")
                    uVert = qI;
                    u = qI.index;
                    mindist = dist[qI.index];
                }
            }

            // ROFL_VAR2(u, mindist)

            //     remove u from Q
            q.erase(q.begin() + iToErase);

            // ROFL_VAR2("After erase", q.size())

            //     for each neighbor v of u still in Q:
            for (int v = 0; v < adjmat.cols(); ++v)
            {
                bool isNeighborInQ = false;
                for (int j = 0; j < q.size(); ++j)
                {
                    if (adjmat(u, v) > 0 && q[j].index == v)
                    {
                        isNeighborInQ = true;
                        break;
                    }
                }
                if (!isNeighborInQ)
                    continue;

                // ROFL_VAR2(q.size(), v);

                //         alt ← dist[u] + Graph.Edges(u, v)
                double alt = mindist + adjmat(u, v);
                //         if alt < dist[v]:
                if (alt < dist[v])
                {
                    //             dist[v] ← alt
                    //             prev[v] ← u
                    // ROFL_VAR1("Updating dist, prev")
                    dist[v] = alt;
                    prev[v] = u;
                }
            }

            // for (int i = 0; i < n; ++i)
            // {
            //     ROFL_VAR3(i, dist[i], prev[i]);
            // }
        }

        // return dist[], prev[]
    }

    void LsomProblem::edgeDiffs2T(int src,
                                  const SomUtils::MatD &Tdiffs,
                                  int n,
                                  SomUtils::MatD &T) const
    {
        // nrs = size(T_diffs, 1);
        int nrs = Tdiffs.rows();
        ROFL_ASSERT(T.cols() == n)
        // booleans_T = boolean(0) * ones(N,1); % alg should stop when all these are 1
        Eigen::ArrayXi booleansT(Eigen::ArrayXi::Ones(n));
        // booleans_T(1) = boolean(1); % node 1 chosen as reference
        booleansT(0) = true;
        // T = zeros(nrs, N);
        T.setZero();
        // adjmat = edges2adjmatrix(edges);
        Eigen::MatrixXi adjMat(Eigen::MatrixXi::Zero(sz_.n_, sz_.n_));
        makeAdjMatFromEdges(adjMat);
        //
        int globalId = src;
        std::vector<double> dist;
        std::vector<int> prev;
        dijkstraSP(sz_.n_, globalId, adjMat, dist, prev);
        std::vector<std::vector<int>> listEdges;
        dijkstraBTedges(globalId, sz_.n_, prev, edges_, listEdges);

        for (int i = 0; i < sz_.n_; ++i)
        {
            if (i == globalId)
                continue;
            // %     fprintf("shortest_p for node %g\n", ii);
            // %     disp(shortest_p)
            // %     fprintf("length for node %g\n", ii);
            // %     disp(length)
            // %     fprintf("edge_path for node %g\n", ii);
            // %     disp(edge_path)
            auto edgePath = listEdges[i];
            for (int j = 0; j < edgePath.size(); ++j)
            {
                // ROFL_VAR6(Tdiffs.col(edgePath[j]).transpose(), T.col(i).transpose(), Tdiffs.col(edgePath[j]).rows(), Tdiffs.col(edgePath[j]).cols(), T.col(i).rows(), T.col(i).cols())

                T.col(i) += Tdiffs.col(edgePath[j]);
            }
            T.col(i) *= -1;
            //     for ep = edge_path
            //         T(:,ii) = T(:,ii) + T_diffs(:,ep);
            //         disp('');
            //     end
            //     T(:,ii) = -T(:,ii);
        }
    }

    bool LsomProblem::recoverySEdN(int staircaseStepIdx,
                                   const SomUtils::VecMatD &RmanoptOut, const SomUtils::MatD &TmanoptOut, const SomUtils::MatD &LambdasManoptOut,
                                   SomUtils::VecMatD &Rrecovered, SomUtils::MatD &Trecovered, SomUtils::MatD &LambdasRecovered)
    {
        rsRecoverySuccess_ = true;
        // ROFL_ASSERT(Rrecovered.size() == sz_.n_ && Trecovered.rows() == sz_.d_ && Trecovered.cols() == sz_.n_ && LambdasRecovered.rows() == sz_.n_ && LambdasRecovered.cols() == 1)

        // !! In the way recovery on SE(d)^N is formulated now, we have to perform it even if nrs = d

        int nrs = TmanoptOut.rows();

        LambdasRecovered = LambdasManoptOut;

        if (nrs == sz_.d_)
        {
            ROFL_VAR1("nrs == d case -> direct assignment")
            Rrecovered = RmanoptOut;
            Trecovered = TmanoptOut;
            rsRecoverySuccess_ = true;
            return rsRecoverySuccess_;
        }

        int lowDeg = 2; // TODO: not necessarily 2 in more complex graph cases (?)

        Eigen::ArrayXi nodeDegrees(Eigen::ArrayXi::Zero(sz_.n_));
        computeNodeDegrees(nodeDegrees);

        // auto nodesHighDeg = nodeDegrees > lowDeg;
        Eigen::ArrayXi nodesHighDeg(Eigen::ArrayXi::Zero(sz_.n_));
        Eigen::ArrayXi nodesLowDeg(Eigen::ArrayXi::Zero(sz_.n_));

        for (int i = 0; i < sz_.n_; ++i)
        {
            if (nodeDegrees(i, 0) > lowDeg)
                nodesHighDeg(i, 0) = 1;
            else
                nodesLowDeg(i, 0) = 1;
        }
        ROFL_VAR1(nodeDegrees.transpose());
        ROFL_VAR1(nodesHighDeg.transpose());
        ROFL_VAR1(nodesLowDeg.transpose())

        // [T_edges, T1_offset] = make_T_edges(T_manopt_out, edges);
        SomUtils::MatD Tedges(SomUtils::MatD::Zero(nrs, numEdges_));
        makeTedges(TmanoptOut, Tedges);

        // RT_stacked_high_deg = [ matStackH(R_manopt_out( :, :, nodes_high_deg)), T_edges ];
        auto numNodesHighDeg = nodesHighDeg.sum();
        auto numNodesLowDeg = nodesLowDeg.sum();
        ROFL_VAR1(numNodesHighDeg);
        SomUtils::MatD RTstackedHighDeg(SomUtils::MatD::Zero(nrs, sz_.d_ * numNodesHighDeg + Tedges.cols()));
        SomUtils::MatD RstackedHighDeg(SomUtils::MatD::Zero(nrs, sz_.d_ * numNodesHighDeg));
        SomUtils::VecMatD RmanoptOutHighDeg;
        for (int i = 0; i < sz_.n_; ++i)
        {
            if (nodesHighDeg(i, 0) != 0)
                RmanoptOutHighDeg.push_back(RmanoptOut[i]);
        }
        ROFL_VAR1("hstack call from here");
        SomUtils::hstack(RmanoptOutHighDeg, RstackedHighDeg);
        RTstackedHighDeg.block(0, 0, nrs, sz_.d_ * numNodesHighDeg) = RstackedHighDeg;
        RTstackedHighDeg.block(0, sz_.d_ * numNodesHighDeg, nrs, numEdges_) = Tedges;

        // ROFL_VAR1(RTstackedHighDeg)

        if (!nodesLowDeg.any())
        {
            ROFL_VAR1("NO nodes low deg!");

            SomUtils::MatD QxEdges(SomUtils::MatD::Zero(nrs, nrs));
            POCRotateToMinimizeLastEntries(RTstackedHighDeg, QxEdges);
            SomUtils::VecMatD Rtilde2edgesHD(numNodesHighDeg, SomUtils::MatD::Zero(nrs, sz_.d_));
            int highDegId = 0;
            for (int i = 0; i < sz_.n_; ++i)
            {
                if (nodesHighDeg(i, 0) != 0)
                {
                    Rtilde2edgesHD[highDegId] = QxEdges * RmanoptOut[i];
                    Rrecovered[i] = Rtilde2edgesHD[highDegId].block(0, 0, sz_.d_, sz_.d_);
                    highDegId++;
                }
            }
            ROFL_ASSERT(highDegId == numNodesHighDeg)
            SomUtils::MatD TdiffsShifted = QxEdges * Tedges; // this has last row to 0
            edgeDiffs2T(src_, TdiffsShifted.block(0, 0, sz_.d_, TdiffsShifted.cols()), sz_.n_, Trecovered);
        }
        else
        {
            ROFL_VAR1("There are low degree nodes!");

            SomUtils::MatD Qalign = SomUtils::MatD::Zero(nrs, nrs);
            align3d(RTstackedHighDeg, Qalign);
            SomUtils::MatD TijsScaled(SomUtils::MatD::Zero(sz_.d_, numEdges_));
            makeTijsScaled(tijs_, LambdasManoptOut, TijsScaled);

            SomUtils::VecMatD Tij2degRecovery(numNodesLowDeg, SomUtils::MatD::Zero(sz_.d_, lowDeg));
            SomUtils::VecMatD TijTilde2degRecovery(numNodesLowDeg, SomUtils::MatD::Zero(nrs, lowDeg));
            int lowDegId = 0;

            for (int nodeId = 0; nodeId < sz_.n_; nodeId++)
            {
                if (nodeDegrees[nodeId] == lowDeg)
                {
                    SomUtils::MatD Tij1j2(SomUtils::MatD::Zero(sz_.d_, lowDeg));
                    SomUtils::MatD Tij1j2Tilde(SomUtils::MatD::Zero(nrs, lowDeg));
                    makeTij1j2sEdges(nodeId, nodeDegrees, Tedges, TijsScaled, Tij1j2, Tij1j2Tilde);
                    Tij2degRecovery[lowDegId] = Tij1j2;
                    TijTilde2degRecovery[lowDegId] = Tij1j2Tilde;
                    lowDegId++;
                }
            }

            SomUtils::VecMatD TijTilde2degRecoveryShifted(TijTilde2degRecovery.size(), SomUtils::MatD::Zero(nrs, lowDeg)); // OBS. different naming than MATLAB (where it's just overwritten)!
            for (int i = 0; i < TijTilde2degRecovery.size(); ++i)
            {
                TijTilde2degRecoveryShifted[i] = Qalign * TijTilde2degRecovery[i];
            }

            // X.R(:,:,nodes_low_deg)
            SomUtils::VecMatD Rlow;
            for (int nodeId = 0; nodeId < sz_.n_; nodeId++)
            {
                if (nodeDegrees[nodeId] == lowDeg)
                {
                    Rlow.push_back(RmanoptOut[nodeId]);
                }
            }

            SomUtils::VecMatD RiTildeEst(numNodesLowDeg, SomUtils::MatD::Zero(sz_.d_, sz_.d_));
            SomUtils::VecMatD QxEdges(numNodesLowDeg, SomUtils::MatD::Zero(nrs, nrs));
            SomUtils::VecMatD QbRecovery(numNodesLowDeg, SomUtils::MatD::Zero(sz_.d_, sz_.d_));
            // const SomUtils::VecMatD &Ri_tilde2,
            // const SomUtils::VecMatD &Tij_tilde,
            // SomUtils::VecMatD &Ri_est,
            // SomUtils::VecMatD &Qx,
            // SomUtils::VecMatD &Qb,

            ROFL_VAR1(numNodesLowDeg)
            ROFL_VAR1(TijTilde2degRecoveryShifted.size())
            RbRecoveryLsom(Rlow, TijTilde2degRecoveryShifted, RiTildeEst, QxEdges, QbRecovery); // missing plus/minus RbEst param...

            // R_recovered(:,:,nodes_low_deg) = RitildeEst(1:d,:,:)
            ROFL_VAR1(nodesLowDeg)
            int lowDegId2 = 0;
            for (int nodeId = 0; nodeId < sz_.n_; nodeId++)
            {
                if (nodeDegrees[nodeId] <= lowDeg)
                {
                    Rrecovered[nodeId] = RiTildeEst[lowDegId2].topRows(sz_.d_);
                    lowDegId2++;
                }
            }

            // R_tilde2_HD = multiprod(repmat(Qalign,...), X.R(:,:,nodes_high_deg))
            SomUtils::VecMatD Rtilde2HD;
            for (int nodeId = 0; nodeId < sz_.n_; nodeId++)
            {
                if (nodeDegrees[nodeId] > lowDeg)
                {
                    Rtilde2HD.push_back(Qalign * RmanoptOut[nodeId]);
                }
            }

            // R_recovered(:,:,nodes_high_deg) = R_tilde2_HD(1:d,:,:)
            int highDegId2 = 0;
            for (int nodeId = 0; nodeId < sz_.n_; nodeId++)
            {
                if (nodeDegrees[nodeId] > lowDeg)
                {
                    Rrecovered[nodeId] = Rtilde2HD[highDegId2].topRows(sz_.d_);
                    highDegId2++;
                }
            }

            // low_deg_nodes_ids = find(node_degrees <= low_deg)
            std::vector<int> lowDegNodesIds;
            for (int i = 0; i < sz_.n_; i++)
                if (nodeDegrees[i] <= lowDeg)
                    lowDegNodesIds.push_back(i);

            for (int ii = 0; ii < sz_.n_; ii++)
            {
                auto it = std::find(lowDegNodesIds.begin(), lowDegNodesIds.end(), ii);
                if (it != lowDegNodesIds.end())
                {
                    int idLowDeg = it - lowDegNodesIds.begin();
                    SomUtils::MatD Pi = SomUtils::MatD::Zero(sz_.d_, sz_.d_);
                    recoverRdeg2(TijTilde2degRecovery, idLowDeg, Pi);
                    Rrecovered[ii] = Pi * Rrecovered[ii];
                }
            }

            std::cout << "multidet(R_recovered)" << std::endl;
            std::vector<double> multidetRrecovered(sz_.n_);
            SomUtils::multidet(Rrecovered, multidetRrecovered);
            for (int i = 0; i < sz_.n_; ++i)
            {
                ROFL_VAR2(i, multidetRrecovered[i])
            }

            SomUtils::MatD TdiffsShifted = Qalign * Tedges; // this has last rows to 0
            SomUtils::MatD T_recovered_pre = SomUtils::MatD::Zero(sz_.d_, numEdges_);
            recoverTedges(TdiffsShifted.topRows(sz_.d_),
                          nodeDegrees,
                          lowDeg, TijTilde2degRecovery, T_recovered_pre);
            Trecovered = SomUtils::MatD::Zero(sz_.d_, sz_.n_);
            edgeDiffs2T(src_, T_recovered_pre, sz_.n_, Trecovered);

            auto lambdas_recovered = LambdasManoptOut; // TODO: check if this is correct
        }

        // // checking that cost has not changed during "recovery" X_recovered.T = T_recovered;
        // // X_recovered.R = R_recovered;
        // // cost_out = rsom_cost_base(X_recovered, problem_struct_next);
        // // disp("cost_out")
        // // disp(cost_out)

        if (reluScaleCompensation_)
        {
            ROFL_VAR1("costEigenRelu(RmanoptOut, TmanoptOut, LambdasManoptOut) after recoverySEdN")
            ROFL_VAR1(costEigenRelu(RmanoptOut, TmanoptOut, LambdasManoptOut))
        }
        else
        {
            ROFL_VAR1("costEigen(RmanoptOut, TmanoptOut, LambdasManoptOut) after recoverySEdN")
            ROFL_VAR1(costEigen(RmanoptOut, TmanoptOut, LambdasManoptOut))
        }

        // SomUtils::MatD Xrecovered(SomUtils::MatD::Zero(sz_.d_, sz_.d_ * sz_.n_ + sz_.d_ * sz_.n_));
        // SomUtils::MatD RrecoveredSt(SomUtils::MatD::Zero(sz_.d_, sz_.d_ * sz_.n_));
        // ROFL_VAR1("hstack call from here");
        // SomUtils::hstack(Rrecovered, RrecoveredSt);
        // ROFL_VAR1(RrecoveredSt);
        // Xrecovered.block(0, 0, sz_.d_, RrecoveredSt.cols()) = RrecoveredSt;
        // Xrecovered.block(0, RrecoveredSt.cols(), sz_.d_, Trecovered.cols()) = Trecovered;

        // ROFL_VAR1("Before end of recoverySEdN()")
        // //  disp("[matStackH(X_gt.R); matStackH(R_recovered)]");
        // //  disp([matStackH(X_gt.R); matStackH(R_recovered)]);
        // for (int i = 0; i < sz_.n_; ++i)
        // {
        //     ROFL_VAR3(i, Rgt_[i], Rrecovered[i])
        //     ROFL_VAR2(i, Tgt_.col(i).transpose())
        //     ROFL_VAR2(TmanoptOut.col(i).transpose(), Trecovered.col(i).transpose())
        // }

        std::vector<double> multidetRrecovered(sz_.n_);
        SomUtils::multidet(Rrecovered, multidetRrecovered);

        ROFL_VAR1("multidet(R_recovered)")
        for (int i = 0; i < sz_.n_; ++i)
        {
            ROFL_VAR2(i, multidetRrecovered[i])
        }

        // Verify each determinant is either +1 or -1 (within tolerance)
        const double tol = 1e-6;
        for (std::size_t i = 0; i < multidetRrecovered.size(); ++i)
        {
            double val = multidetRrecovered[i];
            if (std::abs(std::abs(val) - 1.0) > tol)
            {
                // ROFL_VAR2("Determinant not +/-1 at index ", static_cast<int>(i));
                // ROFL_VAR2("Value: ", val);
                rsRecoverySuccess_ = false;
                break;
            }
        }
        // if (rsRecoverySuccess_)
        // {
        //     // ROFL_VAR1("All recovered rotation determinants are +/-1");
        // }

        return rsRecoverySuccess_;
    }

    bool LsomProblem::globalize(int src,
                                const SomUtils::VecMatD &Rsedn, const SomUtils::MatD &Tsedn, const SomUtils::MatD &LambdasIn,
                                SomUtils::VecMatD &Rout, SomUtils::MatD &Tout, SomUtils::MatD &LambdasOut)
    {
        // R_recovered -> Rsedn i.e., Rrecovered
        // T_recovered -> Tsedn

        // GLOBALIZATION! -> probably put it in another function?
        // R_global = R_recovered(:,:,1) * X_gt.R(:,:,1)'; %!!
        auto Rglobal = Rsedn[src] * Rgt_[src].transpose();
        ROFL_VAR1(Rglobal)

        // code for making all rotations global at once
        // R_recovered_global = multiprod(repmat(R_global', 1, 1, N), R_recovered);
        SomUtils::VecMatD RrecoveredGlobal(sz_.n_, SomUtils::MatD::Zero(sz_.d_, sz_.d_));
        for (int i = 0; i < sz_.n_; ++i)
        {
            RrecoveredGlobal[i] = Rglobal.transpose() * Rsedn[i];
        }
        // disp("[matStackH(X_gt.R); matStackH(R_recovered_global)]");
        // disp([matStackH(X_gt.R); matStackH(R_recovered_global)]);
        for (int i = 0; i < sz_.n_; ++i)
        {
            ROFL_VAR4(i, Rgt_[i], RrecoveredGlobal[i], SomUtils::isEqualFloats(Rgt_[i], RrecoveredGlobal[i]))
        }

        double lambdaFactor = LambdasGt_(src) / LambdasIn(src); // should be the same for all edges
        LambdasOut = lambdaFactor * LambdasIn;

        ROFL_VAR2(LambdasGt_.transpose(), LambdasIn.transpose());

        // [T_edges, ~] = make_T_edges(T_recovered, edges);
        // T_edges_scaled = make_tijs_scaled(lambda_factor * ones(num_edges, 1), T_edges);
        // T_edges_scaled2 = T_edges_scaled;
        // for ii = 1:num_edges
        //     T_edges_scaled2(:,ii) = R_global' * T_edges_scaled(:,ii);
        // T_recovered_global_pre_shift = edge_diffs_2_T(T_edges_scaled2, edges, N);
        // T_recovered_global = T_recovered_global_pre_shift;
        // for ii = 1:N
        //     T_recovered_global(:, ii) = T_recovered_global_pre_shift(:,ii) + X_gt.T(:,base_node_id);
        SomUtils::MatD Tedges(SomUtils::MatD::Zero(sz_.d_, numEdges_));
        makeTedges(Tsedn, Tedges);
        SomUtils::MatD TedgesScaled = lambdaFactor * Tedges;
        SomUtils::MatD TedgesScaled2(SomUtils::MatD::Zero(sz_.d_, numEdges_));
        for (int i = 0; i < numEdges_; ++i)
        {
            TedgesScaled2.col(i) = Rglobal.transpose() * TedgesScaled.col(i);
        }
        // T_recovered_global_pre_shift = edge_diffs_2_T(T_edges_scaled2, edges, N);
        // T_recovered_global = T_recovered_global_pre_shift;
        // for ii = 1:N
        //     T_recovered_global(:, ii) = T_recovered_global_pre_shift(:,ii) + X_gt.T(:,base_node_id);
        SomUtils::MatD TrecoveredGlobalPreShift(SomUtils::MatD::Zero(sz_.d_, sz_.n_));
        edgeDiffs2T(src, TedgesScaled2, sz_.n_, TrecoveredGlobalPreShift);
        SomUtils::MatD TrecoveredGlobal(SomUtils::MatD::Zero(sz_.d_, sz_.n_));
        for (int i = 0; i < sz_.n_; ++i)
        {
            TrecoveredGlobal.col(i) = TrecoveredGlobalPreShift.col(i) + Tgt_.col(src);
        }

        // disp([X_gt.T; T_recovered_global]);
        ROFL_VAR2(Tgt_, TrecoveredGlobal)

        // lambda_factor = X_gt.lambda(1) / lambdas_recovered(1); %should be the same for all edges
        // lambdas_recovered_global = lambda_factor * lambdas_recovered;

        // Checking recovery success
        // for ii = 1:N
        rsRecoverySuccess_ = true;
        for (int i = 0; i < sz_.n_; ++i)
        {
            //     R_gt_i = X_gt.R(:,:,ii);
            auto RgtI = Rgt_[i];
            //     R_recov_i_global = R_recovered_global(:,:,ii); %GLOBAL!
            auto RrecovIglobal = RrecoveredGlobal[i];
            //     fprintf("ii %g\n", ii);
            ROFL_VAR1(i)
            //     % rotations
            //     disp("R_gt_i, R_recov_i_global");
            //     disp([R_gt_i, R_recov_i_global]);
            //     disp("is_equal_floats(R_gt_i, R_recov_i_global)")
            //     disp(is_equal_floats(R_gt_i, R_recov_i_global))
            ROFL_VAR2(RgtI, RrecovIglobal)
            //     if (~is_equal_floats(R_gt_i, R_recov_i_global))
            // %         error("rot found NOT equal")
            //         fprintf("ERROR in recovery: R_GLOBAL\n");
            if (!SomUtils::isEqualFloats(RgtI, RrecovIglobal))
            {
                ROFL_VAR1("ERROR in recovery: R_GLOBAL")
                rsRecoverySuccess_ = false;
                // ROFL_ASSERT(0)
            }
            //     % translations
            //     T_gt_i = X_gt.T(:,ii);
            auto TgtI = Tgt_.col(i);
            //     T_recov_i_global = T_recovered_global(:,ii);
            auto TrecovIglobal = TrecoveredGlobal.col(i);
            //     disp("[X_gt.T, T_recovered]");
            //     disp([T_gt_i, T_recov_i_global]);
            ROFL_VAR4(i, TgtI.transpose(), Tsedn.col(i).transpose(), TrecovIglobal.transpose());

            //     disp("is_equal_floats(T_gt_i, T_recov_i_global)")
            //     disp(is_equal_floats(T_gt_i, T_recov_i_global))
            ROFL_VAR1(SomUtils::isEqualFloats(TgtI, TrecovIglobal))
            //     if (~is_equal_floats(T_gt_i, T_recov_i_global))
            // %         error("transl found NOT equal")
            //         fprintf("ERROR in recovery: T_GLOBAL\n");
            if (!SomUtils::isEqualFloats(TgtI, TrecovIglobal, 1e-3))
            {
                ROFL_VAR1("ERROR in recovery: T_GLOBAL")
                rsRecoverySuccess_ = false;
                // ROFL_ASSERT(0)
            }
        }

        ROFL_VAR2(LambdasGt_.transpose(), LambdasOut.transpose())
        if ((LambdasGt_ - LambdasOut).norm() > 1e-3)
        {
            ROFL_VAR2("ERROR in recovery: LAMBDA_GLOBAL", (LambdasGt_ - LambdasOut).norm())
            rsRecoverySuccess_ = false;
            // ROFL_ASSERT(0)
        }

        // fprintf("rs_recovery_success: %g\n", rs_recovery_success);
        ROFL_VAR1(rsRecoverySuccess_)

        // X_recovered_global.R = R_recovered_global;
        // X_recovered_global.T = T_recovered_global;
        // cost_out_global = rsom_cost_base(X_recovered_global, problem_struct_next);
        // disp("cost_out_global")
        // disp(cost_out_global)
        // SomUtils::MatD Xout(SomUtils::MatD::Zero( sz_.d_ * sz_.n_ + sz_.d_ * sz_.n_ + numEdges_, 1));
        // ROFL_VAR1(RoutSt);
        // Xout.block(0, 0, sz_.d_, RoutSt.cols()) = RoutSt;
        // Xout.block(0, RoutSt.cols(), sz_.d_, Tout.cols()) = TrecoveredGlobal;
        // Xout.block(0, RoutSt.cols() + Tout.cols(), numEdges_, LambdasOut.cols()) = LambdasOut;

        Rout = RrecoveredGlobal;
        Tout = TrecoveredGlobal;

        if (reluScaleCompensation_)
        {
            ROFL_VAR1("costEigenRelu(Rout, Tout, LambdasOut)")
            ROFL_VAR1(costEigenRelu(Rout, Tout, LambdasOut))
        }
        else
        {
            ROFL_VAR1("costEigen(Rout, Tout, LambdasOut)")
            ROFL_VAR1(costEigen(Rout, Tout, LambdasOut))
        }

        // DETERMINANTS CHECK
        std::vector<double> multidetRrecovered, multidetRrecoveredGlobal;
        // disp('multidet(R_recovered)')
        // disp(multidet(R_recovered))
        SomUtils::multidet(Rsedn, multidetRrecovered);
        for (int i = 0; i < sz_.n_; ++i)
            ROFL_VAR2(i, multidetRrecovered[i]);

        // disp('multidet(R_recovered_global)')
        // disp(multidet(R_recovered_global))
        SomUtils::multidet(Rout, multidetRrecoveredGlobal);
        for (int i = 0; i < sz_.n_; ++i)
            ROFL_VAR2(i, multidetRrecoveredGlobal[i]);

        return rsRecoverySuccess_;
    }

    void LsomProblem::align3d(const SomUtils::MatD &v, SomUtils::MatD &Qalign) const
    {
        // vFlat=reshape(v,size(v,1),[]);
        // auto QalignLocal = Qalign; // this is a local variable to hold the result before transposing it
        SomUtils::MatD vFlat = v; // this is already flattened if v is a matrix; this step would be needed if v is a tensor
        // [U,~,~]=svd(vFlat);
        Eigen::JacobiSVD<SomUtils::MatD> svd(vFlat, Eigen::ComputeThinU | Eigen::ComputeThinV);
        SomUtils::MatD U = svd.matrixU();
        // Qalign=fliplr(orthCompleteBasis(U(:,4:end)))';
        auto QalignTmp = Qalign; // this is a local variable to hold the result before applying fliplr() on it
        orthCompleteBasis(U.block(0, 3, U.rows(), U.cols() - 3), QalignTmp);
        ROFL_VAR2(Qalign.rows(), Qalign.cols());
        fliplr(QalignTmp, Qalign); // flipping to match the expected output format
        Qalign.transposeInPlace(); // transposing to match the expected output format
    }

    void LsomProblem::align2dNbPoses(const SomUtils::MatD &v, SomUtils::MatD &Qx) const
    {
        // compute orthComplement(v(:,:,iPose)) size SCOPE
        // function vOrth=orthComplement(v)
        // r=size(v,2);
        // [U,S,V]=svd(v);
        // vOrth=U(:,r+1:end);

        // ROFL_VAR2(v, Qx);

        int tmp1rows = 0, tmp1cols = 0;
        {
            int r = v.cols();
            ROFL_VAR2(v.rows(), v.cols());
            Eigen::JacobiSVD<SomUtils::MatD> svd(v, Eigen::ComputeFullU | Eigen::ComputeFullV);
            SomUtils::MatD U = svd.matrixU();
            SomUtils::MatD vOrth = U.block(0, r, U.rows(), U.cols() - r);
            tmp1rows = vOrth.rows();
            tmp1cols = vOrth.cols();
            ROFL_VAR2(tmp1rows, tmp1cols);
        } // end of SCOPE

        // Q=fliplr(orthComplement(v(:,:,iPose)));

        SomUtils::MatD tmp = SomUtils::MatD::Zero(tmp1rows, tmp1cols);
        orthComplement(v, tmp);

        ROFL_VAR1("Calling fliplr(tmp, Q)")
        SomUtils::MatD Q = SomUtils::MatD::Zero(tmp1rows, tmp1cols);
        ROFL_VAR4(tmp.rows(), Q.rows(), tmp.cols(), Q.cols());
        fliplr(tmp, Q);

        int nr = 0, nc = 0;
        { // compute orthCompleteBasis(Q) size SCOPE
            // [n,p]=size(Q);
            // [U,~,V]=svd([Q zeros(n,n-p)]);
            // Q=U*V';
            int n = Q.rows();
            int p = Q.cols();
            SomUtils::MatD tmpQ(SomUtils::MatD::Zero(n, n));
            tmpQ.block(0, 0, n, p) = Q; // filling the left part with Q
            Eigen::JacobiSVD<SomUtils::MatD> svd(tmpQ, Eigen::ComputeFullU | Eigen::ComputeFullV);
            SomUtils::MatD U = svd.matrixU();
            SomUtils::MatD V = svd.matrixV();
            auto QQ = U * V.transpose();
            nr = QQ.rows();
            nc = QQ.cols();
            ROFL_VAR2(nr, nc);
        } // end of SCOPE

        SomUtils::MatD orthCompleteBasisQtransp = SomUtils::MatD::Zero(nr, nc);
        orthCompleteBasis(Q, orthCompleteBasisQtransp);
        auto orthCompleteBasisQ = orthCompleteBasisQtransp.transpose();

        // Qx(:,:,iPose)=flipud(orthCompleteBasis(Q)');
        flipud(orthCompleteBasisQ, Qx);
    }

    void LsomProblem::align2dNbPoses(const SomUtils::VecMatD &v, SomUtils::VecMatD &Qx) const
    {
        // nbPoses=size(v,3);
        // Qx=repmat(zeros(size(v,1)),[1 1 nbPoses]);
        // for iPose=1:nbPoses

        Qx.resize(v.size(), SomUtils::MatD::Zero(v[0].rows(), v[0].rows()));
        int nbPoses = v.size();
        ROFL_VAR2(nbPoses, Qx.size());
        for (int iPose = 0; iPose < nbPoses; ++iPose)
        {
            align2dNbPoses(v[iPose], Qx[iPose]);
        }
    }

    void LsomProblem::RbRecovery(const SomUtils::MatD &RiTilde2, const SomUtils::MatD &TijTilde,
                                 SomUtils::MatD &RiEst, SomUtils::MatD &Qx, SomUtils::MatD &Qb) const
    {
        //     % base case, for single pose
        //     if norm(Tij_tilde(4:end,:),'fro')/numel(Tij_tilde(4:end,:))>1e-5
        //         error('Tij_tilde expected to have p-3 lines equal to zero')
        // TODO: add assert check later
        auto tmp = TijTilde.block(sz_.d_, 0, TijTilde.rows() - sz_.d_, TijTilde.cols());
        if (TijTilde.rows() > sz_.d_ && tmp.norm() > 1e-5)
        {
            ROFL_ERR("Tij_tilde expected to have p-d lines equal to zero");
            ROFL_ASSERT(false);
        }

        //     Qx=align2d_nbPoses(Tij_tilde);
        int p = Qx.rows();
        align2dNbPoses(TijTilde, Qx);
        ROFL_VAR1(Qx);
        //     Qbot=Qx(:,d+1:end)';
        auto Qbot = Qx.block(0, sz_.d_, Qx.rows(), Qx.cols() - sz_.d_).transpose();
        //     Rcal_bot=Qx(3:end,:)*Ri_tilde2;
        auto RcalBot = Qx.block(2, 0, Qx.rows() - 2, Qx.cols()) * RiTilde2;
        //     Qbot_right=Qbot(:,d:end);
        auto QbotRight = Qbot.block(0, sz_.d_ - 1, Qbot.rows(), Qbot.cols() - sz_.d_ + 1);
        //     [URCal_bot,~,~]=svd(Rcal_bot);
        Eigen::JacobiSVD<SomUtils::MatD> svd(RcalBot, Eigen::ComputeFullU | Eigen::ComputeFullV);
        SomUtils::MatD URCalBot = svd.matrixU();
        //     Rcal_bot_N=URCal_bot(:,2:end);
        auto RcalBotN = URCalBot.block(0, 1, URCalBot.rows(), URCalBot.cols() - 1);
        //     Rb_est=procrustes_R(Qbot_right',Rcal_bot_N);
        SomUtils::MatD RbEst = SomUtils::MatD::Zero(p - 2, p - 2); // TODO: Dymanic size
        procrustesR(QbotRight.transpose(), RcalBotN, RbEst);
        //     Qb = blkdiag(eye(2),Rb_est');
        Qb.setZero();
        Qb.block(0, 0, 2, 2) = Eigen::MatrixXd::Identity(2, 2);
        ROFL_VAR1(p)
        Qb.block(2, 2, p - 2, p - 2) = RbEst.transpose();
        //     Ri_est=Qx'*Qb*Qx*Ri_tilde2;
        RiEst = Qx.transpose() * Qb * Qx * RiTilde2;
    }

    void LsomProblem::procrustesR(const SomUtils::MatD &X, const SomUtils::MatD &Y, SomUtils::MatD &R) const
    {
        // function R=procrustesR(X,Y)
        // nb_dim=size(X,1);
        int nbDim = X.rows();
        // [U,~,V]=svd(Y*X');
        Eigen::JacobiSVD<SomUtils::MatD> svd(Y * X.transpose(), Eigen::ComputeFullU | Eigen::ComputeFullV);
        SomUtils::MatD U = svd.matrixU();
        SomUtils::MatD V = svd.matrixV();
        // R=U*diag([ones(nb_dim-1,1);det(U*V')])*V';
        SomUtils::MatD tmpDiag = SomUtils::MatD::Ones(nbDim, 1);
        tmpDiag(nbDim - 1, 0) = (U * V.transpose()).determinant();
        R = U * tmpDiag.asDiagonal() * V.transpose();
    }

    void LsomProblem::RbRecovery(const SomUtils::VecMatD &RiTilde2, const SomUtils::VecMatD &TijTilde,
                                 SomUtils::VecMatD &RiEst, SomUtils::VecMatD &Qx, SomUtils::VecMatD &Qb) const
    {
        // nbPoses=size(Ri_tilde2, 3);
        int nbPoses = RiTilde2.size();

        // d = size(Ri_tilde2, 2);
        int d = RiTilde2[0].cols(); // assuming all RiTilde2 matrices have the same number of cols
        // p = size(Ri_tilde2, 1);
        int p = RiTilde2[0].rows(); // assuming all RiTilde2 matrices have the same number of rows

        RiEst.resize(nbPoses, SomUtils::MatD::Zero(p, d));

        Qx.clear();
        Qb.clear();

        // if nbPoses>1
        //     Ri_est=zeros(size(Ri_tilde2));
        //     Qx=zeros(p,p);
        //     Qb=zeros(p,p);
        //     for iPose=1:nbPoses
        //         [Ri_est(:,:,iPose),Qx(:,:,iPose),Qb(:,:,iPose)]= ...
        //             RbRecovery(Ri_tilde2(:,:,iPose),Tij_tilde(:,:,iPose));
        // if (nbPoses > 1) //TODO: add single pose case later

        for (int iPose = 0; iPose < nbPoses; ++iPose)
        {
            SomUtils::MatD RiEstPose(SomUtils::MatD::Zero(p, d));
            SomUtils::MatD QxPose(SomUtils::MatD::Zero(p, p));
            SomUtils::MatD QbPose(SomUtils::MatD::Zero(p, p));
            RbRecovery(RiTilde2[iPose], TijTilde[iPose], RiEstPose, QxPose, QbPose);
            RiEst[iPose] = RiEstPose;
            Qx.push_back(QxPose);
            Qb.push_back(QbPose);
        }
    }

    // Single-pose base case
    void LsomProblem::RbRecoveryLsom(const SomUtils::MatD &RiTilde2, const SomUtils::MatD &TijTilde, bool pmRbEst,
                                     SomUtils::MatD &RiEst, SomUtils::MatD &Qx, SomUtils::MatD &Qb) const
    {
        int d = RiTilde2.cols();
        int p = RiTilde2.rows();

        // Initialize Qx as the identity matrix
        // Qx.resize(p, p);
        // Qx.setIdentity();
        ROFL_VAR2(p, d);
        ROFL_VAR1(RiTilde2);
        ROFL_VAR1(TijTilde);
        ROFL_VAR1(Qx);
        align2dNbPoses(TijTilde, Qx);
        SomUtils::MatD Qbot = Qx.rightCols(p - d).transpose();             // Qx(:,d+1:end)'
        SomUtils::MatD Rcal_bot = Qx.bottomRows(p - 2) * RiTilde2;         // Qx(3:end,:)*Ri_tilde2
        SomUtils::MatD Qbot_right = Qbot.rightCols(Qbot.cols() - (d - 1)); // Qbot(:,d:end)

        Eigen::JacobiSVD<SomUtils::MatD> svd(Rcal_bot, Eigen::ComputeFullU);
        SomUtils::MatD URCal_bot = svd.matrixU();
        SomUtils::MatD Rcal_bot_N = URCal_bot.rightCols(URCal_bot.cols() - 1); // URCal_bot(:,2:end)

        SomUtils::MatD RbEst = SomUtils::MatD::Zero(p - 2, p - 2); // Initialize RbEst with the correct size
        if (pmRbEst)
        {
            procrustesR(Qbot_right.transpose(), Rcal_bot_N, RbEst);
        }
        else
            procrustesR(Qbot_right.transpose(), -Rcal_bot_N, RbEst);

        // Qb = blkdiag(eye(2), Rb_est')
        Qb = SomUtils::MatD::Zero(p, p);
        Qb.topLeftCorner(2, 2) = SomUtils::MatD::Identity(2, 2);
        Qb.bottomRightCorner(RbEst.cols(), RbEst.rows()) = RbEst.transpose();

        RiEst = Qx.transpose() * Qb * Qx * RiTilde2;
    }

    // Multi-pose version
    void LsomProblem::RbRecoveryLsom(const SomUtils::VecMatD &Ri_tilde2,
                                     const SomUtils::VecMatD &Tij_tilde,
                                     SomUtils::VecMatD &Ri_est,
                                     SomUtils::VecMatD &Qx,
                                     SomUtils::VecMatD &Qb,
                                     bool pmRbEst) const
    {
        int nbPoses = Ri_tilde2.size();
        ROFL_VAR1(nbPoses);

        // Ri_est.resize(nbPoses, SomUtils::MatD::Zero(Ri_tilde2[0].rows(), Ri_tilde2[0].cols()));
        // Qx.resize(nbPoses, SomUtils::MatD::Zero(Ri_tilde2[0].rows(), Ri_tilde2[0].rows()));
        // Qb.resize(nbPoses, SomUtils::MatD::Zero(Ri_tilde2[0].rows(), Ri_tilde2[0].rows()));

        for (int iPose = 0; iPose < nbPoses; iPose++)
        {
            // recursive call in MATLAB doesn't forward pmRbEst, so it defaults to true

            ROFL_VAR1(iPose)

            RbRecoveryLsom(Ri_tilde2[iPose], Tij_tilde[iPose], true,
                           Ri_est[iPose], Qx[iPose], Qb[iPose]);

            ROFL_VAR5(Ri_tilde2[iPose], Tij_tilde[iPose], Ri_est[iPose], Qx[iPose], Qb[iPose])
        }
    }

    void LsomProblem::recoverRdeg2(const SomUtils::VecMatD &TijTilde2degRecovery, int lowDegNodeId,
                                   SomUtils::MatD &P) const
    {
        //!! this would not work for d!=3

        // v = cross(Tij_tilde_2deg_recovery(1:d,1,low_deg_nodes_id),Tij_tilde_2deg_recovery(1:d,2,low_deg_nodes_id));
        // v_versor = v / norm(v);
        // P = eye(d) - 2 * (v_versor * v_versor');
        Eigen::Vector3d tmp1 = TijTilde2degRecovery[lowDegNodeId].block(0, 0, sz_.d_, 1);
        Eigen::Vector3d tmp2 = TijTilde2degRecovery[lowDegNodeId].block(0, 1, sz_.d_, 1);
        Eigen::Vector3d v = tmp1.cross(tmp2);
        Eigen::Vector3d vVersor = v.normalized();
        P.resize(sz_.d_, sz_.d_);
        P = Eigen::Matrix3d::Identity();
        P -= 2 * (vVersor * vVersor.transpose());
    }

    void LsomProblem::recoverTedges(const SomUtils::MatD &Tedges,
                                    const Eigen::ArrayXi &nodeDegrees, int lowDeg,
                                    const SomUtils::VecMatD &TijTilde2degRecovery, SomUtils::MatD &TedgesShifted) const
    {
        TedgesShifted = Tedges;

        // low_deg_nodes_ids = find(node_degrees <= low_deg)
        std::vector<int> lowDegNodesIds;
        for (int i = 0; i < (int)nodeDegrees.size(); i++)
            if (nodeDegrees(i, 0) <= lowDeg)
                lowDegNodesIds.push_back(i);

        SomUtils::MatD P = SomUtils::MatD::Identity(sz_.d_, sz_.d_); // declared once, filled by reference inside recover_R_deg2

        for (int ee = 0; ee < edges_.rows(); ee++)
        {
            int ii = (int)edges_(ee, 0);

            auto it = std::find(lowDegNodesIds.begin(), lowDegNodesIds.end(), ii);
            if (it != lowDegNodesIds.end())
            {
                int id_low_deg = it - lowDegNodesIds.begin();
                recoverRdeg2(TijTilde2degRecovery, id_low_deg, P);
                TedgesShifted.col(ee) = P * Tedges.col(ee);
            }
        }
    }

} // end of namespace ROPTLIB