---
layout: post
title: The Bernstein–von Mises theorem
date: 2026-12-08
description: Intuition for the BvM theorem, and why credible intervals become confidence intervals
related_posts: false
---

<figure class="text-center">
  <img src="/assets/img/bvm/exam_day.jpg" alt="Hazy Paris on the day of the exam" class="img-fluid rounded">
  <figcaption class="caption">Hazy Paris on the day of the exam</figcaption>
</figure>

This semester I had the opportunity to attend a course on Bayesian asymptotics given by [Judith Rousseau] as part of the [IASD master's program]. The class was a true pleasure (although fast-paced and condensed), and it peaked with a celebrated theorem known as the Bernstein–von Mises (BvM) theorem, for which I will try to give some intuition and present important results in the following posts.

## From the MLE to the BvM

First, a reminder on the frequentist “version” of the BvM: asymptotic normality of the MLE.

**Theorem (frequentist).** Under classic regularity assumptions on a parametric model, with invertible Fisher information[^fisher], the MLE $$\hat\theta_n$$ is consistent and asymptotically normal, assuming $$\theta_0$$ is the true parameter:

$$
\hat\theta_n \xrightarrow{P_{\theta_0}} \theta_0 \qquad\text{and}\qquad \sqrt{n}\,\big(\hat\theta_n - \theta_0\big) \xrightarrow{d} \mathcal N\big(0,\ I(\theta_0)^{-1}\big).
$$

And for the Bayesian counterpart:

**Bernstein–von Mises property (Bayesian).** Under regularity assumptions, let $$\Pi_n = \Pi(\cdot \mid X^{(n)}) \circ T_n^{-1}$$ be the push-forward of the posterior under the rescaling map $$T_n(\theta) = \sqrt{n}\,\big(\theta - \hat\theta_n\big)$$. The BvM theorem says that $$\Pi_n$$ converges in total variation to a centered Gaussian, in $$P_{\theta_0}$$-probability:

$$
\big\Vert  \Pi_n - \mathcal N\big(0,\ I(\theta_0)^{-1}\big) \big\Vert _{TV} \xrightarrow{P_{\theta_0}} 0 \qquad \text{as } n \to \infty .
$$

In the figures, we simulate from a Poisson model with $$\theta_0 = 2$$ and a Gamma$$(2, 1)$$ prior.

<figure class="text-center">
  <img src="/assets/img/bvm/fig1_densities.gif" alt="Posterior of the rescaled parameter against its Gaussian limit" class="img-fluid rounded">
  <figcaption class="caption">Posterior density of \(\sqrt{n}(\theta - \hat\theta_n)\) as one simulated dataset grows, against its BvM normal limit.</figcaption>
</figure>

This theorem is reassuring for several reasons:

- It means that as data accumulates, our prior beliefs (true or false) become less and less important, so long as our prior gives some positive mass around the true parameter.
- $$I(\theta_0)^{-1}$$ is the best possible asymptotic variance (think of the [Cramér–Rao bound](https://en.wikipedia.org/wiki/Cram%C3%A9r%E2%80%93Rao_bound)), and the posterior attains it. So the BvM says the posterior is an "efficient" estimator.
- This allows us to bridge frequentist and Bayesian points of view, see the section on credible intervals below.

## Why it works: LAN

As the theorem is quite technical, a good starting point would be to give some intuition. One of the three conditions of the BvM theorem is for the model to have a LAN (locally asymptotically normal) expansion, an idea due to Le Cam, around the true parameter $$\theta_0$$, meaning that:

**LAN expansion.** For every sequence $$h_n \to h$$ in $$\mathbb{R}^d$$:

$$
\ell_n\Big(\theta_0 + \frac{h_n}{\sqrt{n}}\Big) - \ell_n(\theta_0) = \frac{1}{\sqrt{n}} \sum_{i=1}^n h^\top \dot\ell_{\theta_0}(X_i) - \frac{1}{2}\, h^\top I(\theta_0)\, h + o_{P_{\theta_0}}(1),
$$

where $$\ell_n(\theta) = \sum_{i=1}^n \log f_\theta(X_i)$$, and $$o_{P_{\theta_0}}(1)$$ is a term that goes to $$0$$ in probability[^prob].

The idea behind asymptotic normality arises from the log likelihood being asymptotically quadratic in a neighborhood of $$\theta_0$$.

As a toy example, if we assume a statistical model with exactly quadratic log-likelihood:

$$
\ell_n(\theta) = U + Z^\top \theta - \frac{1}{2}\, \theta^\top K \theta, \qquad U \in \mathbb{R},\ Z \in \mathbb{R}^d \text{ (random)},\ \theta \in \mathbb{R}^d,\ K \in \mathcal M_{d \times d} \text{ (random)},
$$

then the model has observed Fisher information $$K$$, and MLE:

$$
\hat\theta = K^{-1} Z
$$

If $$K$$ is constant[^gauss], then the distribution of the MLE is

$$
\hat\theta \sim \mathcal N\big(\theta,\, K^{-1}\big).
$$

LAN says that, close to $$\theta_0$$, the log-likelihood behaves like this toy example, up to an $$o_{P_{\theta_0}}(1)$$ term. Now for the idea of the proof.

<details markdown="1" open>
<summary><b>Idea of proof</b></summary>

Let $$L_n(\theta) = e^{\ell_n(\theta)}$$ be the likelihood. Dividing numerator and denominator by $$L_n(\theta_0)$$, which does not depend on $$\theta$$, the posterior density of $$\theta$$ is

$$
\pi(\theta \mid X^{(n)}) = \frac{L_n(\theta)\,\pi(\theta)}{\int_\Theta L_n(\theta')\,\pi(\theta')\,d\theta'}
= \frac{\frac{L_n(\theta)}{L_n(\theta_0)}\,\pi(\theta)}{\int_\Theta \frac{L_n(\theta')}{L_n(\theta_0)}\,\pi(\theta')\,d\theta'}
= \frac{e^{\ell_n(\theta) - \ell_n(\theta_0)}\,\pi(\theta)}{D_n},
\qquad
D_n = \int_\Theta e^{\ell_n(\theta') - \ell_n(\theta_0)}\,\pi(\theta')\,d\theta' .
$$

With the local change of variable $$u = \sqrt{n}(\theta - \theta_0)$$, i.e. $$\theta = \theta_0 + u/\sqrt{n}$$ (for a quick reminder on changing variables, see [this post](https://stats.hohoweiya.xyz/2020/02/24/BvM/)), the posterior density of $$u$$ is

$$
\tilde\pi_n(u) = \frac{e^{\ell_n(\theta_0 + u/\sqrt{n}) - \ell_n(\theta_0)}\, \pi\big(\theta_0 + \tfrac{u}{\sqrt{n}}\big)\, n^{-d/2}}{D_n},
$$

where the factor $$n^{-d/2}$$ is the Jacobian of the change of variable $$u \mapsto \theta_0 + u/\sqrt{n}$$ in $$\mathbb{R}^d$$.
For fixed $$u$$, as $$n \to \infty$$ (since $$\pi$$ is continuous at $$\theta_0$$, and by LAN):

$$
\pi\Big(\theta_0 + \frac{u}{\sqrt{n}}\Big) \to \pi(\theta_0),
\qquad
\ell_n\Big(\theta_0 + \frac{u}{\sqrt{n}}\Big) - \ell_n(\theta_0) = u^\top S_n - \frac12\, u^\top I(\theta_0)\, u + o_{P_{\theta_0}}(1),
$$

where $$S_n = \frac{1}{\sqrt{n}} \sum_{i=1}^n \dot\ell_{\theta_0}(X_i)$$. Hence, heuristically,

$$
\tilde\pi_n(u) \approx \frac{e^{u^\top S_n - \frac12 u^\top I(\theta_0) u}}{\int_{\mathbb{R}^d} e^{v^\top S_n - \frac12 v^\top I(\theta_0) v}\, dv},
$$

which is the density of $$\mathcal N\big(I(\theta_0)^{-1} S_n,\ I(\theta_0)^{-1}\big)$$. Recentring at $$\tilde\theta_n = \theta_0 + \frac{1}{\sqrt{n}} I(\theta_0)^{-1} S_n$$:

$$
\sqrt{n}\,(\theta - \tilde\theta_n) \mid X^{(n)} \;\approx\; \mathcal N\big(0,\ I(\theta_0)^{-1}\big).
$$

</details>

So the result holds locally; the full proof deals with the rest of the posterior using tests.

## Consequence: credible intervals and confidence intervals

One direct consequence of the BvM is that it bridges between the frequentist concept of a “confidence interval” and the Bayesian approach of “credible regions”. To illustrate the difference, let’s assume $$X_1, \dots, X_n \sim \mathcal N(\theta, 1)$$, and we want to provide some estimate for $$\theta$$.

### Frequentist approach

Using the Normal quantile $$z_{0.975} = \Phi^{-1}(0.975) \approx 1.96$$, we construct the confidence interval

$$
C = \Big[\bar X_n - \frac{z_{0.975}}{\sqrt{n}},\ \bar X_n + \frac{z_{0.975}}{\sqrt{n}}\Big],
$$

and then $$P_\theta(\theta \in C) = 0.95$$ for all $$\theta \in \mathbb{R}$$.
In the frequentist view, the parameter $$\theta$$ is fixed, and the randomness comes from data, and hence the interval $$C$$ is random, so the statement means that $$C$$ will contain the true value with probability 0.95.

The frequentist approach is interested in giving guarantees on the accuracy of the repeated procedures. In this case, assume each time nature/the environment provides us some $$\theta_j$$ and data points from the corresponding distribution, then each time the statistician computes the confidence interval $$C_j$$, as in the following (source: [Larry Wasserman's notes](https://www.stat.cmu.edu/~larry/=sml/Bayes.pdf)).

<figure class="text-center">
  <img src="/assets/img/bvm/fig7_repeated_intervals.gif" alt="Confidence intervals over repeated experiments" class="img-fluid rounded">
  <figcaption class="caption">100 repeated experiments, each with its own parameter \(\theta_j\) and \(n = 20\) observations from \(\mathcal N(\theta_j, 1)\). Each bar is the 95% confidence interval.</figcaption>
</figure>

Hence, by the strong law of large numbers

$$
\frac{1}{N} \sum_{j=1}^{N} \mathbf{1}\{\theta_j \in C_j\} \xrightarrow[N \to \infty]{\text{a.s.}} 0.95 .
$$

### Bayesian approach

In the Bayesian view, it is rather the data that is fixed, and the probability is designed to express our uncertainty about $$\theta$$. Hence, given observations $$X^{(n)} = (X_1, \dots, X_n)$$, a data-dependent set $$C(X^{(n)})$$ is a $$(1-\alpha)$$ credible region if

$$
\Pi\big(\theta \in C(X^{(n)}) \,\big\vert \, X^{(n)}\big) = 1 - \alpha,
$$

where $$\Pi(\cdot \mid X^{(n)})$$ is the posterior distribution, and the probability is taken on $$\theta$$, with $$X^{(n)}$$ fixed. This is Bayesian in the sense that it expresses confidence about the parameter given the data. Also, repeating the experiment multiple times need not capture the true parameter 95% of the time (more on this in [the same notes](https://www.stat.cmu.edu/~larry/=sml/Bayes.pdf)).

### Credible intervals are asymptotically confidence intervals

After two paragraphs spent on how different the two notions are, here is an immediate consequence of the BvM: credible intervals are asymptotically frequentist confidence intervals.

**Theorem.** Let $$q_{1,\alpha}(X^{(n)})$$ and $$q_{2,\alpha}(X^{(n)})$$ be the posterior quantiles, so that $$C_\alpha(X^{(n)}) = \big[q_{1,\alpha}(X^{(n)}),\ q_{2,\alpha}(X^{(n)})\big]$$ is the equal-tailed $$(1-\alpha)$$ credible interval. Then

$$
P_{\theta_0}\big(\theta_0 \in C_\alpha(X^{(n)})\big) = P_{\theta_0}\big(q_{1,\alpha}(X^{(n)}) \le \theta_0 \le q_{2,\alpha}(X^{(n)})\big) = 1 - \alpha + o(1).
$$

<figure class="text-center">
  <img src="/assets/img/bvm/fig3_coverage.png" alt="Coverage of the credible interval and of the Wald interval as n grows" class="img-fluid rounded">
  <figcaption class="caption">Frequentist coverage of the 95% credible interval and of the 95% Wald confidence interval, in the Poisson example. Both approach 0.95.</figcaption>
</figure>

<details markdown="1" open>
<summary><b>Proof</b></summary>

**1. Rescale.** For proving this, let's note $$q_{1,\alpha}, q_{2,\alpha}$$ the posterior quantiles such that

$$
\Pi\big(\theta \le q_{1,\alpha} \,\big\vert \, X^{(n)}\big) = \frac{\alpha}{2},
\qquad
\Pi\big(\theta \ge q_{2,\alpha} \,\big\vert \, X^{(n)}\big) = \frac{\alpha}{2}.
$$

Like before, we want to normalize and center on the MLE, so we define $$z_{1,n,\alpha} = \sqrt{n}\,(q_{1,\alpha} - \hat\theta_n)$$ (and similarly $$z_{2,n,\alpha}$$), and $$\Pi_n$$ the push-forward of the posterior under the rescaling map $$\sqrt{n}(\theta - \hat\theta_n)$$.

**2. Use the BvM.** By the BvM, we have that $$\Vert \Pi_n - \mathcal N(0, I^{-1})\Vert _{TV} = o_{P_{\theta_0}}(1)$$.

And hence if $$\Phi_{I^{-1}}$$ is the CDF of $$\mathcal N(0, I^{-1})$$, and $$F_n$$ is the CDF of $$\Pi_n$$, we have that

$$
\Phi_{I^{-1}}(z_{1,n,\alpha}) = \frac{\alpha}{2} + \big(\Phi_{I^{-1}}(z_{1,n,\alpha}) - F_n(z_{1,n,\alpha})\big),
$$

and the last term is uniformly $$o_P(1)$$ (because the TV distance bounds the difference of the CDFs), so $$\Phi_{I^{-1}}(z_{1,n,\alpha}) = \frac{\alpha}{2} + o_P(1)$$.

We take $$\Phi$$ to be the CDF of $$\mathcal N(0,1)$$, and so $$\Phi_{I^{-1}}(x) = \Phi(x\sqrt{I})$$.
Hence,

$$
z_{1,n,\alpha} = \frac{\Phi^{-1}(\alpha/2)}{\sqrt{I(\theta_0)}} + o_P(1).
$$

That is

$$
q_{1,\alpha} = \hat\theta_n + \frac{\Phi^{-1}(\alpha/2)}{\sqrt{n\,I(\theta_0)}} + o_P\big(n^{-1/2}\big),
\qquad
q_{2,\alpha} = \hat\theta_n + \frac{\Phi^{-1}(1 - \alpha/2)}{\sqrt{n\,I(\theta_0)}} + o_P\big(n^{-1/2}\big).
$$

**3. Go frequentist.** Now we move to a frequentist POV. We fix $$\theta_0$$ and the data is random, so $$\hat\theta_n$$, $$q_{1,\alpha}$$ and $$q_{2,\alpha}$$ are random, and we want to show that $$P_{\theta_0}\big(\theta_0 \in [q_{1,\alpha}, q_{2,\alpha}]\big)$$ converges to $$1 - \alpha$$. And so

$$
q_{1,\alpha} \le \theta_0 \le q_{2,\alpha}
\iff
z_{1,n,\alpha} \le T_n \le z_{2,n,\alpha},
\qquad
T_n := \sqrt{n}(\theta_0 - \hat\theta_n),
$$

which reads as

$$
\frac{\Phi^{-1}(\alpha/2)}{\sqrt I} + o_P(1) \;\le\; \sqrt{n}(\theta_0 - \hat\theta_n) \;\le\; \frac{\Phi^{-1}(1 - \alpha/2)}{\sqrt I} + o_P(1).
$$

Hence using the frequentist asymptotic normality of the MLE,

$$
P_{\theta_0}(\theta_0 \in C_\alpha) \to P\Big(\frac{\Phi^{-1}(\alpha/2)}{\sqrt I} \le \mathcal N(0, I^{-1}) \le \frac{\Phi^{-1}(1 - \alpha/2)}{\sqrt I}\Big) = P\Big(\Phi^{-1}\Big(\frac\alpha2\Big) \le Z \le \Phi^{-1}\Big(1 - \frac\alpha2\Big)\Big) = 1 - \alpha,
$$

where $$Z \sim \mathcal N(0,1)$$.

</details>

## Limits and what's next

So maybe the gap between the frequentist and Bayesian camps is not that deep after all. In practice, this theorem is most useful when we can compute the posterior, exactly (as with conjugate priors) or approximately by sampling. And as Judith shows in [this talk](https://bayesian.org/asymptotic-behaviour-of-credible-regions-judith-rousseau/), it need not hold for high- or infinite-dimensional models.

In the next posts, I'll look at what the BvM says about Bayesian tests, why it can break down in real-life settings, and one way to fix this: the bootstrap!

[^fisher]: $$I(\theta) = \mathbb{E}_\theta\big[\dot\ell_\theta(X)\,\dot\ell_\theta(X)^\top\big]$$, the variance of the score $$\dot\ell_\theta = \nabla_\theta \log f_\theta$$.

[^prob]: A sequence of random variables $$Y_n$$ converges to $$0$$ in probability if, for every $$\varepsilon > 0$$, $$P(\vert Y_n\vert  > \varepsilon) \to 0$$ as $$n \to \infty$$.

[Judith Rousseau]: https://dauphine.psl.eu/recherche/cvtheque/rousseau-judith
[IASD master's program]: https://dauphine.psl.eu/en/training/masters-degrees/mathematics-and-applied-mathematics/masters-year-2-artificial-intelligence-systems-data

[^gauss]: And $$Z \sim \mathcal N(K\theta, K)$$, which is the case for instance for $$X_1, \dots, X_n \sim \mathcal N(\theta, 1)$$, where $$Z = \sum_i X_i$$ and $$K = n$$.
