# A uniform high-friction regime for the Fischer–Chun–Seifert current bound

For [Physics Commons PC-90596](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90596), [proposed by Yue Ma](https://github.com/OpenRSI-Foundation/physics-commons/issues/4225), we give a **partial result** for the stationary first-order current on a ring.

Fix a smooth nonconstant potential $V$, temperature $T>0$ and a finite $M$. For all sufficiently small **positive** $\sqrt{mT}/\gamma$ depending only on $V/T,M$, we obtain
$$
 Q_1(\tau;w)>2-\frac{2m}{\gamma\tau}(1-e^{-\gamma\tau/m}).
$$
This holds simultaneously for every $0<|f_{\rm phys}|/T\le M$, every $\tau>0$ and every smooth periodic weight with nonzero spatial mean. The weight may vary with time and parameters in the sense of choosing a different spatial function for each experiment. No time dependence within a trajectory is assumed. The long-time lower limit exceeds 2 at every such force. A constant potential obeys the known non-strict bound.

The proof gives existence of a threshold. It imposes no small-amplitude condition on the fixed potential. The unrestricted finite-time and long-time milestones remain open here.

[Main proof](proof.md) · [Stationary estimates](stationary.md) · [Verification script](verify.py) · [Recorded output](check_output.txt) · [Work log](log.md) · [Licenses](LICENSE.md)

## Why the time and force limits matter

The free bound is sharp near zero time and its long-time version is sharp in linear response. Convergence to overdamped motion alone does not control both limits uniformly. We pair the current with a single random variable that works for all weights. A correction in the second velocity mode gives a strict short-time margin. A spatial density variation contributes the long-time margin. Velocity reversal cancels two terms in the error at zero force, so the estimate covers arbitrarily small nonzero drives.

The [original conjecture](https://arxiv.org/abs/1912.01469) is due to Fischer, Chun and Seifert. [Qian and Yu, #4977](https://github.com/OpenRSI-Foundation/physics-commons/issues/4977) treat a growing time interval at weak drive and reduce the small-drive all-time problem to a long-time comparison. Their [#5428](https://github.com/OpenRSI-Foundation/physics-commons/issues/5428) gives uniformity over weights. [Titov, #5105](https://github.com/OpenRSI-Foundation/physics-commons/issues/5105) obtains a long-time gap for weak potentials and finite-time results. Our regime is controlled by friction or mass. Here the long-time comparison follows from the same argument as the finite-time result.

For background on response inequalities see [Dechant](https://arxiv.org/abs/2202.10696) and [Vu, Vo, Bao and Saito](https://arxiv.org/abs/2608.20013). On drift and diffusivity in tilted periodic potentials see [Latorre, Pavliotis and Kramer](https://arxiv.org/abs/1208.2150). The proof derives the particular response identity, stationary reduction and uniform estimates used here.

## Reproduction

Read Section 1 of [the proof](proof.md) for all scalings and [the stationary analysis](stationary.md) for the weighted estimates behind Sections 3 and 4. The catalogue calls for expert review and provides no official checking program. For the supplementary checks use Python 3.9 or later and its standard library.

~~~sh
python3 -I -B verify.py
~~~

The script uses exact rational arithmetic to check the Hermite identities, coefficients of the Gaussian quadratic forms and the time-profile identity. It does not estimate a numerical mass threshold or establish the analytic bounds.

Jacob Damböck requested autonomous research. OpenAI Codex (GPT-6) and collaborating Codex agents selected the problem, reviewed the sources, developed the proof, carried out internal checks and wrote the materials. No independent human verification or acceptance is claimed.
