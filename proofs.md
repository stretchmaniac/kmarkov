Characterizing k-Markov Triples
====

_Note: GitHub does not render LaTeX very well. VSCode does a much better job._

For our purposes, the $k$-Markov equation is

$$a^2+b^2+c^2+k(ab+bc+ca)=3(k+1)abc\,. $$

On the top of `kmarkov.py` there is a complete characterization of all $k$-Markov triples:

```
If k = -2, 
    (0, 0, 0)
    (1, 1, 0) -- (1, 1, 1)
    For all integers a NOT in {0, 1}:
        (a, a, 0) -- (a, a(4-3a), a) -- (a, 9a(a-1)^2, a(4-3a))<
If k = -1,
    For all integers a:
        (a, a, a)
If k = 0,
    (0, 0, 0)
    (1, 1, 1) -- (1, 2, 1) -- (1, 5, 2)<
                    
            / (-1,2,-1) -- (-1, -5, 2)<
    (-1,-1,1)
            \ (-1, -2, 1)<

If k = 2,
    (0, 0, 0)
    (1, 1, 1) -- (1, 4, 1) -- (1, 25, 4)<
    For all positive integers a:
        (a, -a, 0) -- (a, -9a^2, -a)<
If k is NOT in {-2, -1, 0, 2}:
    (0, 0, 0)
    (1, 1, 1) -- (1, k + 2, 1) -- (1, 2k^2 + 6k + 5, k + 2)<
```

Here `<` indicates the beginning of a full and infinite binary tree with left and right children generated (respectively) by:

$$(a,c,b)\to (a, 3ac-b+k(3ac-a-c),c) $$

$$(a,c,b)\to (c, 3cb - a + k(3cb - c - b), b) $$

The goal of this document is to show that (1) every $k$-Markov triple is present in this characterization, and (2) there are no duplicate triples (order doesn't matter).

General Results
---
For all statements, equality of triples is irrespective of ordering.

**Statement 1**: A triple $(a,b,c)$ is a $k$-Markov for $k=-1$ if and only if $a=b=c$.

**Proof**: When $k=-1$, the $k$-Markov equation is 

$$a^2+b^2+c^2-ab-bc-ca=0$$

or 

$$c=\frac{1}{2}\left(a+b\pm \sqrt{-3(a-b)^2}\right)\,.$$

So if $c\in \mathbb{Z}$, then $a=b$. But then the $k$-Markov equation is $(a-c)^2=0$, or $a=c$. Thus a solution is of the form $(a,a,a)$. 
Conversely, it is easy to check that $(a,a,a)$ is a solution for every $a\in\mathbb{Z}$.

**Statement 2**: A triple $(a,b,c)$ is a $k$-Markov triple with $a=0$ if and only if:
 * $(a,b,c)\in \{(0,x,x):x\in \mathbb{Z}\}$ when $k=-2$
 * $(a,b,c)\in \{(0,x,-x):x\in \mathbb{Z}\}$ when $k=2$
 * $(a,b,c)=(0,0,0)$ when $k\notin \{-2,2\}$.

**Proof**: The $k$-Markov equation with $a=0$ is 

$$b^2+c^2+kbc=0\iff c=\frac{-kb\pm b\sqrt{k^2-4}}{2} \,.$$

If $b=0$, this easily yields the unique solution $(a,b,c)=(0,0,0)$.
Otherwise, for $c$ to be an integer, we require that $k^2-4$ be a square.
The only square that is four less than another square ($k^2$) is zero, and $k^2-4=0\iff k=\pm 2$.

If $k=-2$, the $k$-Markov equation is $(b-c)^2=0 \iff b=c$. 

If $k=2$, the $k$-Markov equation is $(b+c)^2=0\iff b=-c$. 

**Statement 3**: A triple $(a,b,c)$ is a $k$-Markov triple with $a=b$ if and only if
  1. $(a,a,c)\in \{(x,x,0):x\in\mathbb{Z}\}\cup \{(x,x,x(4-3x)):x\in\mathbb{Z}\}$ when $k=-2$.
  2. $(a,a,c)\in \{(x,x,x):x\in\mathbb{Z}\}$ when $k=-1$
  3. $(a,a,c)\in \{(0,0,0),(1,1,1),(1,2,1),(-1,-1,1),(-1,2,-1)\}$ when $k=0$
  4. $(a,a,c)\in \{(0,0,0), (1,1,1), (1,k+2,1)\}$ when $k\notin \{-2,-1,0\}$.

**Proof**: When $a=b$, the $k$-Markov equation is 

$$c^2+c(2ak-3a^2(k+1))+a^2(k+2)=0$$

or 

$$c=\frac{(\text{rational})\pm a \sqrt{(3a(k+1)-2k)^2 - 4(k+2)}}{2}\,. $$

Clearly an integer $c$ requires that $(3a(k+1)-2k)^2-4(k+2)$ be a square.
So either $-4(k+2)$ is zero, or $|4(k+2)|$ is big enough to reach a square adjacent to $(3a(k+1)-2k)^2$, i.e.,

$$|4(k+2)|\geq 2|3a(k+1)-2k|-1\,. $$

 * When $k\geq 1$, this is $9+4k\geq \left|6(a-\frac{1}{2})(k+1)-(k-3)\right|\geq 6(k+1)|a-\frac{1}{2}|-k-3$, or $|a-1/2|\leq \frac{5k+12}{6k+6}\leq \frac{17}{12}<\frac{3}{2}$. Thus either $a=0$ or $a=1$.
 * When $k\leq -2$, this is $-7-4k\geq |6(a-1)(k+1)+2k+6|\geq -6(k+1)|a-1|-2|k+3|$, or $|a-1|\leq \frac{-7-4k+2|k+3|}{-6(k+1)}<1$. Hence $a=1$. 
 * When $k=0$, this is $8\geq |6a|$ or $|a|\leq 4/3$, so $a\in \{-1,0,1\}$.

Let us now proceed methodically by $k$. 

If $k=-2$, the above says nothing, since $-4(k+2)=0$. The $k$-Markov equation is 

$$a^2+a^2+c^2-2(a^2+2ac)=-3a^2c\iff c(c+3a^2-4a)=0\,. $$

This means that a triple $(a,a,c)$ has $c=0$ or $c=a(4-3a)$.
Conversely, it is easy to check that $(a,a,0)$ and $(a,a,a(4-3a))$ are solutions for every integer $a$. 

The $k=-1$ case is a direct consequence of Statement 1.

If $k=0$, we know from above that $a\in \{-1,0,1\}$. Evaluating each by case:
 * If $a=-1$, the Markov equation is $2+c^2=3c$, or $c\in \{1,2\}$. This yields solutions $(-1,-1,1)$ and $(-1,-1,2)$.
 * If $a=0$, Statement 2 says that the only Markov triple is $(0,0,0)$.
 * If $a=1$, the Markov equation is $2+c^2=3c$, or $c\in\{1,2\}$. This yields solutions $(1,1,1)$ and $(1,1,2)$.

If $k=2$, we know from above that $a\in \{0,1\}$. If $a=0$, the $k$-Markov equation is $c^2=0\iff c=0$, yielding solution $(0,0,0)$. 
If $a=1$, the $k$-Markov equation is $2+c^2+2(1+2c)=9c $ or $c\in \{1,4\}$. This yields solutions $(1,1,1)$ and $(1,1,4)$.

If $k\notin \{-2,-1,0,2\}$, we know from above that $a\in \{0,1\}$.
From Statement 2, the only triple with $a=0$ is $(0,0,0)$. If $a=1$, the $k$-Markov equation is 

$$2+c^2+k(1+2c)=3(k+1)c\iff (c-1)(c-(k+2))=0\,,$$

yielding solutions $(1,1,1)$ and $(1,1,k+2)$.

**Statement 4**: A triple $(a,b,c)$ is a $k$-Markov triple with $a=1$ and $k=-2$ if and only if $(a,b,c)\in\{(1,1,1),(1,1,0)\}$. 

**Proof**: It's easy to check that these are indeed solutions. 
In the other direction, the $k$-Markov equation with $a=1$ and $k=-2$ is 

$$1+b^2+c^2-2(b+c+bc)=-3bc\,,$$

or 

$$c=\frac{2-b\pm \sqrt{-b(3b-4)}}{2}\,. $$

The only values of $b$ for which $-b(3b-4)$ is non-negative is $b\in \{0, 1\}$. This easily yields the solutions $(1,0,1)$ and $(1,1,1)$, respectively.

**Statement 5**: Let $(a,b,c)$ be a $k$-Markov triple with $0<|a|\leq |b|\leq |c|$ and no duplicate entries. 
If $k\geq 0$, then either two of $a,b,c$ are negative or none are.
If $k\leq -2$, then either two of $a,b,c$ are positive or none are.

**Proof**:
For the $k\geq 0$ case, We'd like to show that there are no triples with exactly one negative number or three negative numbers.
In both cases, we will use the identity 

$$3bc-a+k(3bc-b-c)=\frac{b^2+kbc+c^2}{a}\qquad \qquad (1) $$

which holds for all $k$-Markov triples where $a\neq 0$.
 * Case 1: WLOG assume $a<0<b<c$ (we won't be using any relative magnitudes of $a$, $b$ or $c$ here). The left side of equation (1) is clearly positive, since $-a>0$ and $3bc-b-c=2bc+(b-1)(c-1)-1\geq 2bc-1>0$.
 On the other hand, the right side of (1) is negative, since $b^2+kbc+c^2>0$ and $a<0$. This is a contradiction.
  * Case 2: Here $c<b<a<0$. The left side of equation (1) again positive, as $3bc>0$, $-a>0$, and $3bc-b-c=2bc+(b-1)(c-1)-1>0$. The right side of (1) is again clearly negative, yielding our contradiction.

For the $k\leq -2$ case, the $k$-Markov equation is 

$$\begin{align*}
&a^2+b^2+c^2+k(ab+bc+ca)=3(k+1)abc \\
&\iff a^2+b^2+c^2+|k|(3abc-ab-bc-ca)=3abc \\
&\iff a^2+b^2+c^2+ \\
&\qquad |k|(2abc+(a-1)(b-1)(c-1)-a-b-c+1)=3abc \quad (2)
\end{align*} $$

If either all of $a,b,c$ are positive, or exactly one is positive, the term $2abc$ is strictly positive, and $(a-1)(b-1)(c-1)$ non-negative.
Moreover, 

$$abc-a-b-c\geq 0$$

when $0<a<b<c$, and

$$abc-a-b-c\geq abc+\min(|a|+|b|-|c|,|a|-|b|+|c|,-|a|+|b|+|c|)$$

is non-negative when exactly one of $a,b,c$ is positive.
In either case,

$$abc+(a-1)(b-1)(c-1)-a-b-c+1>0\,.\qquad (3) $$

Since $|k|\geq 2$, this means that the left side of (2) exceeds the right side by at least 

$$a^2+b^2+c^2+abc+2(a-1)(b-1)(c-1)-2(a+b+c)+2\,, $$

or

$$(a^2-a)+(b^2-b)+(c^2-c)+(abc-a-b-c)+2(a-1)(b-1)(c-1)+2\,. $$

Every term here is non-negative (and $2$ obviously positive), a contradiction.

**Statement 6**: Let $(a,b,c)$ be a $k$-Markov triple with $0<|a|\leq |b|\leq |c|$ and no duplicate entries.
Let $a',b',c'$ be the Vieta jump values of $a$, $b$ and $c$ respectively, i.e. 

$$a' = 3bc - a + k(3bc - b - c)$$

$$b' = 3ca - b + k(3ca - c - a)$$

$$c' = 3ab - c + k(3ab - a - b)$$

Then $|c'|<|b|$, $|a'|>|c|$, and $|b'|>|c|$.

**Proof**: 
Let $f(x)=(x-c)(x-c')$. 
If $\delta\in \mathbb{Z}$ satisfies $f(\delta)<0$, then we must have $\min(c,c')<\delta<\max(c,c')$. 
In particular, if $\delta<c$, then $c'<\delta<c$.
Likewise, if $\delta>c$, then $c'>\delta>c$. 
We can actually say more, since it's not possible for $c'$ to have a different (non-zero) sign from $c$: Statement 5 asserts that the number of positive (or negative) entries cannot change by just one from one triple to the next.
For a given $\delta$ such that $f(\delta)<0$:
 * If $0<\delta<c$, then $0\leq c'<\delta<c$. 
 * If $c<\delta<0$, then $c<\delta<c'\leq 0$. 

Our goal is to show that $|c'|<|b|$, so we will be using $\delta=\pm b$. 
Let's evaluate:

$$\begin{align*}
    f(b)&=(b-c)(b-c') \\
    &= b^2-bc+c'(c-b) \\
    &= b^2-bc+(3ab-c+k(3ab-a-b))(c-b)\\
    &= b^2-bc+3abc-3ab^2-c^2+bc+k(3ab-a-b)(c-b) \\
    &= b^2(1-3a(1+k))+3(k+1)abc-c^2+k(-a-b)(c-b) \\
    &= b^2(1+k-3a(1+k))-c^2+2kba+(3(k+1)abc-k(ab+bc+ca)) \\
    &= b^2(1+k-3a(1+k))+a^2+b^2+2kba \\
    &= a^2-b^2(3a(k+1)-k-2-2ak/b)\,.
\end{align*}$$

and, similarly,

$$\begin{align*}
    f(-b)&= (-b-c)(-b-c')\\
    &= b^2+bc+c'(c+b)\\
    &= b^2+bc+(3ab-c+k(3ab-a-b))(c+b) \\
    &= b^2(1+3a(k+1)-k)+(3(k+1)abc - c^2-k(ab+bc+ca)) \\
    &= b^2(1+3a(k+1)-k)+a^2+b^2 \\
    &= a^2-b^2(k-2-3a(k+1))\,.
\end{align*}$$

Since $|a|\leq |b|$, we have 

$$\begin{align*}f(b)<0&\impliedby 3a(k+1)-k-3-2ak/b>0\\
&\impliedby k(3a-1-2a/b)+3(a-1)>0\end{align*}$$

$$\begin{align*}f(-b)<0&\impliedby k-3-3a(k+1)>0\\
&\impliedby k(1-3a)-3(1+a)>0\,.\end{align*}$$

If $k=0$, we know $|a|<|b|$, so

$$f(b)<0\impliedby k(3a-1-2a/b)+3(a-1)\geq 0 $$

$$f(-b)<0\impliedby k(1-3a)-3(1+a)\geq 0\,. $$

**Case 1**: $k\geq 0$ and $0<a<b<c$. Here we have 

$$k(3a-1-2a/b)+3(a-1)\geq k(3-1-2)+3(a-1)\geq 0\,, $$

with strict inequality if $k>0$. 
This shows that $|c'|<|b|$. 
The other two inequalities $|a'|>|c|$ and $|b'|>|c|$ are routine:

$$\begin{align*}
    a'&=3bc-a+k(3bc-b-c) \\
    &\geq 3bc-a \\
    &> 3bc-c \\
    &> c(3b-1) \\
    b'&=3ca-b+k(3ca-c-a)\\
    &\geq 3ca-b \\
    &\geq c(3a-1)\,.
\end{align*}$$

Here we use the fact that $3bc-b-c=2bc+(b-1)(c-1)-1\geq 0$ (and similarly for $3ca-c-a$).

**Case 2**: $k\geq 0$ and $b<a<0<c$. 

For $|c'|<|b|$ (using $f(-b)$):

$$\begin{align*}
    k(1-3a)-3(1+a)&=k(1+3|a|)-3(1-|a|) \\
    &\geq 3|a|-3 \\&\geq 0
\end{align*}$$

with strict inequality if $k>0$.
For $a'$ and $b'$:

$$\begin{align*}
    a'&=3bc-a+k(3bc-b-c) \\
    &=-3|bc|+|a|+k(|b|-3|bc|-|c|) \\
    &\leq |a|-3|bc| \\
    &\leq -2|bc| \\
    &<-|c|\\
    b'&=3ca-b+k(3ca-c-a) \\
    &= -3|ca|+|b|+k(|a|-3|ac|-|c|) \\
    &\leq |b|-3|ca| \\
    &< -|c|\,.
\end{align*}$$

**Case 3**: $k\geq 0$ and $c<b<0<a$.

For $|c'|<|b|$ (using $f(b)$):

$$\begin{align*}
    k(3a-1-2a/b)+3(a-1)&= k(3|a|-1+2|a/b|)+3(|a|-1) \\
    &\geq 3k|a| \\
    &\geq 0
\end{align*}$$

with strict inequality if $k>0$. For $a'$ and $b'$:

$$\begin{align*}
    a'&=3bc-a+k(3bc-b-c) \\
    &=3|bc|+|a|+k(3|bc|+|b|+|c|) \\
    &>|c| \\
    b'&=3ca-b+k(3ca-c-a) \\
    &=-3|ca|+|b|+k(|c|-3|ca|-|a|) \\
    &\leq |b|-3|ca| \\
    &<-|c|\,. 
\end{align*}$$

**Case 4**: $k\geq 0$ and $c<a<0<b$.

For $|c'|<|b|$, the situation is identical to **Case 2**.
For $a'$ and $b'$:

$$\begin{align*}
    a'&=3bc-a+k(3bc-b-c)\\
    &= -3|bc|+|a|+k(|c|-3|bc|-|b|) \\
    &\leq |a|-3|bc| \\
    &<-|c|\\
    b'&=3ca-b+k(3ca-c-a) \\
    &=3|ca|-|b|+k(3|ca|+|c|+|a|) \\
    &\geq 3|ca|-|b| \\
    &>|c|\,.
\end{align*}$$

For the remaining cases, Statement 1 says that all triples $(a,b,c)$ for $k=-1$ have $a=b=c$. 
Thus we can ignore the $k=-1$ case and assume that $k<-1$ instead of $k<0$ for the remaining four cases.

**Case 5**: $k<-1$ and $c<b<a<0$.

For $|c'|<|b|$ (using $f(b)$):

$$\begin{align*}
    k(3a-1-2a/b)+3(a-1)&= -|k|(-3|a|-1-2|a/b|)+3(1-|a|) \\
    &=|k|(3|a|+1+2|a/b|)+3(1-|a|) \\
    &\geq |k|(3|a|+1)+3(1-|a|) \\
    &\geq |a|(3|k|-3)+|k|+3 \\
    &>0\,.
\end{align*}$$

For $a'$ and $b'$:

$$\begin{align*}
    a'&=3bc-a+k(3bc-b-c) \\
    &= 3|bc|+|a|-|k|(3|bc|+|b|+|c|) \\
    &\leq 3|bc|+|a|-3|bc|-|b|-|c| \\
    &\leq |a|-|b|-|c| \\
    &<-|c| \\
    b'&=3ca-b+k(3ca-c-a) \\
    &= 3|ca|+|b|-|k|(3|ca|+|c|+|a|) \\
    &\leq 3|ca|+|b|-6|ca|-2|c|-2|a| \\
    &\leq -3|ca|+(|b|-|c|)-|c|-2|a| \\
    &<-|c|\,.
\end{align*}$$

**Case 6**: $k<-1$ and $c<0<a<b$.

For $|c'|<|b|$ (using $f(-b)$):

$$\begin{align*}
    k(1-3a)-3(1+a)&= -|k|(1-3|a|)-3(1+|a|) \\
    &=|k|(3|a|-1)-3(1+|a|) \\
    &\geq 6|a|-2-3-3|a| \\
    &\geq 3|a|-5\,.
\end{align*}$$

This is strictly positive when $|a|>1$. 
If $|a|=1$ and $k=-2$, Statement 4 asserts that $(a,b,c)$ contains a duplicate entry.
So suppose $|a|=1$ and $|k|\geq 3$. 
Then 

$$\begin{align*}
    k(1-3a)-3(1+a)&\geq 6|a|-6\geq 0\,.
\end{align*}$$

Since $|a|<|b|$ in this case, non-strict inequality is sufficient.
For $a'$ and $b'$:

$$\begin{align*}
    a'&=3bc-a+k(3bc-b-c) \\
    &= -3|bc|-|a|-|k|(-3|bc|-|b|+|c|) \\
    &=-3|bc|-|a|+|k|(3|bc|+|b|-|c|) \\
    &\geq -3|bc|-|a|+6|bc|+2|b|-2|c| \\
    &\geq 3|bc|+(2|b|-|a|)-2|c| \\
    &>|c|(3|b|-2) \\
    &>|c|\\
    b'&=3ca-b+k(3ca-c-a) \\
    &=-3|ca|-|b|-|k|(-3|ca|+|c|-|a|) \\
    &=-3|ca|-|b|+|k|(3|ca|+|a|-|c|) \\
    &=|c|(3|ka|-3|a|-|k|)+|k||a|-|b| \\
    &\geq |c|(3|ka|-3|a|-|k|-1) +(|c|-|b|) \\
    &\geq |c|((|k|-1)(3|a|-1)-2)\,.
\end{align*}$$

This is greater than $|c|$ if $|k|>2$ or $|a|>1$. 
But statement 4 says that if $a=1$ and $k=-2$, the only triples $(a,b,c)$ have duplicates and fall outside the scope of our current statement.

**Case 7**: $k<-1$ and $a<0<b<c$.

For $|c'|<|b|$ (using $f(b)$):

$$\begin{align*}
    k(3a-1-2a/b)+3(a-1)&=-|k|(-3|a|-1+2|a/b|)+3(-|a|-1) \\
    &=|k|(3|a|+1-2|a/b|)-3(|a|+1) \\
    &\geq |k|(3|a|-1)-3(|a|+1)\,.
\end{align*}$$

This is the same form that appears in  **Case 6**.

For $|a'|$ and $|b'|$:

$$\begin{align*}
    a'&=3bc-a+k(3bc-b-c) \\
    &= 3|bc|+|a|-|k|(3|bc|-|b|-|c|) \\
    &=3|bc|+|a|+|k|(|c|-|b|-3|bc|) \\
    &\leq 3|bc|+|a|+2|c|-2|b|-6|bc| \\
    &\leq -3|bc|-2|c|+(|a|-|b|)-|b| \\
    &< -|c|(3|b|-2) \\
    &< -|c|\\
    b'&=3ca-b+k(3ca-c-a)\\
    &=-3|ca|-|b|-|k|(-3|ca|-|c|+|a|) \\
    &= -3|ca|-|b|+|k|(3|ca|+|c|-|a|) \\
    &\geq -3|ca|-|b|+6|ca|+2|c|-2|a| \\
    &\geq (3|ca|-|a|)+(|c|-|b|)+(|c|-|a|) \\
    &>2|ca|+(|ca|-|a|) \\
    &>|c|\,.
\end{align*}$$

Note again that $|bc|-|b|-|c|+1=(|b|-1)(|c|-1)\geq 0$.

**Case 8**: $k<-1$ and $b<0<a<c$.

For $|c'|<|b|$, the situation is equivalent to **Case 6**.

For $a'$ and $b'$:

$$\begin{align*}
    a'&=3bc-a+k(3bc-b-c) \\
    &= -3|bc|-|a|-|k|(-3|bc|+|b|-|c|) \\
    &= -3|bc|-|a|+|k|(3|bc|+|c|-|b|) \\
    &\geq -3|bc|-|a|+6|bc|+2|c|-2|b| \\
    &\geq 3|bc|-|a|+2(|c|-|b|) \\
    &\geq 2|bc|+(|bc|-|a|) \\
    &>|c| \\
    b'&=3ca-b+k(3ca-c-a) \\
    &= 3|ca|+|b|-|k|(3|ca|-|c|-|a|) \\
    &= 3|ca|+|b|+|k|(|c|-|a|-3|ca|) \\
    &= |c|(3|a|+|k|-3|ak|)+|b|-|ka| \\
    &= |c|(3|a|+|k|-3|ak|+1)+(|b|-|c|) - |ka| \\
    &< |c|((3|a|-1)(-|k|+1)+2)\,.
\end{align*}$$

If $|a|>1$ or $|k|>2$, this means $|b'|<-|c|$.
But if $k=-2$ and $a=1$, Statement 4 asserts that $(a,b,c)$ contains a duplicate entry, which falls outside the scope of the current statement.

**Statement 7**: 
Let $(a,b,c)$ be a $k$-Markov triple with $0<|a|\leq |b|\leq |c|$ and no duplicate entries.
Let $a',b',c'$ be the Vieta jump values of $a$, $b$ and $c$, respectively.
Then $(a',b,c)\neq (a,b',c)$, even without considering order.
Also, $(a',b,c)$ and $(a,b',c)$ consists of non-zero entries with no duplicates.

_Proof_: We know from Statement 6 that $|a'|>|c|\geq |a|$. 
If $(a',b,c)=(a,b',c)$, then it must be that $a'=b'$. 
But then $a=b$, a contradiction. 

For the second part, we know that $|a'|>|c|\geq |b|$, so $a'\neq b$ and $a'\neq c$. This means that $(a',b,c)$ contains no zero entries and no duplicates. A parallel argument suffices for $(a,b',c)$.


Classification
---

We use the notation $(a,b,c)\to \begin{cases}(a',b,c)\\(a,b',c)\\(a,b,c')\end{cases}$ to display the three possible Vieta jumps that a triple can make.

### $k=-2$
Let $(a,b,c)$ be a triple. Statement 2 characterizes all triples with one entry zero: $(a,b,c)\in \{(0,x,x):x\in \mathbb{Z}\}$. 
For $x=0$, we have jumps 

$$(0,0,0)\to \begin{cases}
    (0,0,0) \\ (0,0,0) \\ (0,0,0)
\end{cases}\,.$$

This shows its singleton status. For $x=1$:

$$(0,1,1)\to \begin{cases}
    (1,1,1) \\ (0,1,1) \\ (0,1,1)
\end{cases}$$

with 

$$(1,1,1)\to \begin{cases}
    (0,1,1) \\ (1,0,1) \\ (1,1,0)
\end{cases}$$

This shows that $(0,1,1)$ and $(1,1,1)$ are a so-called "isolated pair" (the only one among all $k$).
For all other $x$, we have 

$$(0,x,x)\to\begin{cases}
    (x(4-3x),x,x) \\ (0,x,x) \\ (0,x,x)
\end{cases}$$

with 

$$(x(4-3x),x,x)\to\begin{cases}
    (0,x,x)\\ (x(4-3x),9x(x-1)^2,x) \\ (x(4-3x), x, 9x(x-1)^2)
\end{cases}\,.$$

Note that $x(4-3x)=9x(x-1)^2$ has no integral solutions with $x\neq 0$, so the triple $(x(4-3x),9x(x-1)^2,x)$ does not have duplicate entries.
Moreover, if $x\notin\{0,1\}$, $(x,x(4-3x),9x(x-1)^2)=(y,y(4-3y),9y(y-1)^2)$ implies that $x=y$ (even without considering order, since $x$ and $y$ have the smallest magnitude in their respective triple).

Statement 3 characterizes all triples with duplicate entries; we've seen them above already. 
All triples without duplicates and without zero entries have Vieta jumps to strictly smaller triples by Statement 6 ("smaller" here means in terms of the magnitude of largest entry).
In particular, they must be reachable by Vieta jump to a triple of the form $(x(4-3x), x, 9x(x-1)^2)$ (with $x\notin\{0,1\}$), since that is the only option from above that isn't a singleton or isolated pair.

Statement 7 assures us that the trees generated by Vieta jumps from $(x,x(4-3x),9x(x-1)^2)$ ($x\notin \{0,1\}$) are full binary trees, as the root triple $(x,x(4-3x),9x(x-1)^2)$ contains no duplicates or zero entries.

Finally, identical triples cannot occur in two distinct places within the full binary trees, as a triple has a unique path of Vieta jumps to a triple of the form $(x,x(4-3x),9x(x-1)^2)$, and Vieta jumps are reversible.

### $k=-1$

Statement 1 completely characterizes all triples $(a,b,b)$ for $k=-1$.

### $k=0$

Statement 2 characterizes all triples with zero as an entry. 
There is only one, $(0,0,0)$. 
This triple is a singleton, as 

$$(0,0,0)\to\begin{cases}
    (0,0,0)\\(0,0,0)\\(0,0,0)
\end{cases}\,.$$

Statement 3 characterizes all triples with duplicate entries; for $k=0$ they are $(0,0,0),(1,1,1),(1,2,1),(-1,-1,1),(-1,2,-1)$. 
We've already considered $(0,0,0)$, let's look at the others: 

$$(1,1,1)\to\begin{cases}
    (2,1,1) \\ (1,2,1) \\ (1,1,2)
\end{cases}$$

$$(1,2,1)\to\begin{cases}
    (5,2,1) \\ (1,1,1) \\ (1,2,5)
\end{cases}\,.$$

This takes care of $(1,1,1)$ and $(1,2,1)$. For the remaining:

$$(-1,-1,1)\to \begin{cases}
    (-2,-1,1) \\ (-1,-2,1) \\ (-1,-1,2)
\end{cases}$$

$$(-1,2,-1)\to\begin{cases}
    (-5,2,-1) \\ (-1,1,-1) \\ (-1,2,-5)
\end{cases}$$

Hence we get the unique tree 

```
(1,1,1) -- (1,2,1) -- (1,5,2)< 

        / (-1,2,-1) -- (-1, -5, 2)<
(-1,-1,1)
        \ (-1, -2, 1)<
```
Statement 3 characterizes all triples with duplicate entries; we've seen them above already. 
All triples without duplicates and without zero entries have Vieta jumps to strictly smaller triples by Statement 6 ("smaller" here means in terms of the magnitude of largest entry).
In particular, they must be reachable by Vieta jump to a triple in $\{(1,2,1),(-1,2,-1),(-1,-1,1)\}$, since those are the only options from above that isn't a singleton.

Statement 7 assures us that the trees generated by $(1,5,2)$, $(-1,-5,2)$ and $(-1,-2,1)$ are full binary trees.

Finally, identical triples cannot occur in two distinct places within the full binary trees, as a triple has a unique path of Vieta jumps to a one of $(1,5,2)$, $(-1,-5,2)$ or $(-1,-2,1)$ and Vieta jumps are reversible.

### $k=2$

Statement 2 characterizes all triples with zero as an entry.
For $k=2$, these are $(0,x,-x)$ for all integer $x$.
When $x=0$, we have the triple $(0,0,0)$ which has the usual jumps:

$$(0,0,0)\to\begin{cases}
    (0,0,0) \\ (0,0,0) \\ (0,0,0)
\end{cases}$$

For non-zero $x$, we have 

$$(0,x,-x)\to\begin{cases}
    (-9x^2,x,-x) \\ (0,x,-x) \\ (0,x,-x)
\end{cases}\,.$$

When $x\neq 0$, the triple $(x,-9x^2,-x)$ consists of unique, non-zero entries. 
Considering $x,y\geq 0$, we clearly have $(0,x,-x)=(0,y,-y)\implies x=y$ (even without considering order). 

Statement 3 characterizes all triples with duplicate entries; they are $(0,0,0), (1,1,1), (1,4,1)$.
We've seen $(0,0,0)$ already, but not $(1,1,1)$ or $(1,4,1)$. 
We have 

$$(1,1,1)\to \begin{cases}
    (4,1,1) \\ (1,4,1) \\ (1,1,4)
\end{cases}$$

and 

$$(1,4,1)\to\begin{cases}
    (25,4,1) \\ (1,1,1) \\ (1,4,25)
\end{cases}\,.$$

All triples without duplicate entries and without zero entries have Vieta jumps to strictly smaller triples by Statement 6 ("smaller" here means in terms of the magnitude of largest entry).
In particular, they must be reachable by Vieta jump to a triple in $\{(1,1,1),(1,4,1)\}\cup \{(0,x,-x):x>0\}$, since those are the only options from above that isn't a singleton.

Statement 7 assures us that the trees generated by $(x,-9x^2,-x)$ and $(1,25,4)$ are full binary trees.

Finally, identical triples cannot occur in two distinct places within the full binary trees, as a triple has a unique path of Vieta jumps to a one of $(1,25,4)$, or $(x,-9x^2,-x)$ for some positive $x$, and Vieta jumps are reversible.

### $k\notin \{-2,-1,0,2\}$

Statement 2 characterizes all triples with zero as an entry; there is only $(0,0,0)$ when $k\notin \{-2,2\}$. 
The triple $(0,0,0)$ has the usual jumps: 

$$(0,0,0)\to\begin{cases}
    (0,0,0) \\ (0,0,0) \\ (0,0,0)
\end{cases}\,.$$

Statement 3 characterizes all triples with duplicate entries, for $k\notin \{-2,-1,0\}$ these are $(0,0,0), (1,1,1)$ and $(1,k+2,1)$.
We've already seen $(0,0,0)$.
We find that 

$$(1,1,1)\to\begin{cases}
    (2+k,1,1) \\ (1,2+k,1) \\ (1,1,2+k)
\end{cases}$$

and 

$$(1,2+k,1)\to\begin{cases}
    (2k^2 + 6k + 5,2+k,1) \\ (1,1,1) \\ (1,2+k,2k^2+6k+5)
\end{cases}\,.$$

Now $2+k=0$ only when $k=-2$, and $2k^2+6k+5=0$ has no solutions for integer $k$. 
Moreover, $2+k=2k^2+6k+5$ has $k=-1$ as its only integer solution. 
So when $k\notin \{-2,-1,0,2\}$, the triple $(1,2+k,2k^2+6k+5)$ is a triple with distinct, non-zero entries.

All triples without duplicate entries and without zero entries have Vieta jumps to strictly smaller triples by Statement 6 ("smaller" here means in terms of the magnitude of largest entry).
In particular, they must be reachable by Vieta jump to a triple in $\{(1,1,1),(1,k+2,1)\}$, since those are the only options from above that isn't a singleton.

Statement 7 assures us that the tree generated by $(1,2k^2+6k+5,k+2)$ is a full binary tree.

Finally, identical triples cannot occur in two distinct places within the full binary tree, as a triple has a unique path of Vieta jumps to $(1,k+2,1)$, and Vieta jumps are reversible.








